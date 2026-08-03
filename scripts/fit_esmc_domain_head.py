#!/usr/bin/env python3
"""Fit a calibrated VHH-versus-human-VH source-domain ESM-C head."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from sklearn.cluster import MiniBatchKMeans
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    average_precision_score,
    balanced_accuracy_score,
    brier_score_loss,
    matthews_corrcoef,
    roc_auc_score,
)
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.preprocessing import StandardScaler


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def load_mapping(path: Path):
    identifiers: list[str] = []
    labels: list[int] = []
    with path.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            identifiers.append(row["record_id"])
            labels.append(int(row["label"]))
    return identifiers, np.asarray(labels, dtype=np.int8)


def load_embeddings(mapping_path: Path, manifest_path: Path):
    identifiers, labels = load_mapping(mapping_path)
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    vectors: list[np.ndarray] = []
    for identifier in identifiers:
        result = manifest["results"].get(identifier)
        if not result or result.get("status") != "PASS":
            raise RuntimeError(f"Missing successful embedding for {identifier}")
        with np.load(result["embedding_artifact"], allow_pickle=False) as arrays:
            vectors.append(arrays["embedding"].astype(np.float64))
    return identifiers, np.stack(vectors), labels


def sequence_descriptors(path: Path, identifiers: list[str]) -> np.ndarray:
    records: dict[str, str] = {}
    record_id: str | None = None
    chunks: list[str] = []
    for raw_line in path.read_text(encoding="utf-8").splitlines() + [">"]:
        line = raw_line.strip()
        if line.startswith(">"):
            if record_id is not None:
                records[record_id] = "".join(chunks).upper()
            record_id = line[1:].split()[0] if len(line) > 1 else None
            chunks = []
        elif line:
            chunks.append(line)
    amino_acids = "ACDEFGHIKLMNPQRSTVWY"
    vectors: list[list[float]] = []
    for identifier in identifiers:
        sequence = records[identifier]
        length = len(sequence)
        vector = [sequence.count(aa) / length for aa in amino_acids]
        vector.extend([length / 150.0, sequence.count("C") / length, sequence.count("P") / length])
        vectors.append(vector)
    return np.asarray(vectors, dtype=np.float64)


def make_groups(x: np.ndarray, y: np.ndarray, clusters_per_class: int = 12) -> np.ndarray:
    groups = np.empty(len(y), dtype=np.int32)
    for label in (0, 1):
        indexes = np.flatnonzero(y == label)
        cluster = MiniBatchKMeans(
            n_clusters=clusters_per_class,
            random_state=20260801 + label,
            n_init=10,
            batch_size=512,
            max_iter=200,
        ).fit_predict(x[indexes])
        groups[indexes] = label * 100 + cluster
    return groups


def fit_predict(x_train, y_train, x_test, c_value):
    scaler = StandardScaler().fit(x_train)
    model = LogisticRegression(
        C=c_value,
        class_weight="balanced",
        solver="liblinear",
        max_iter=2000,
        random_state=20260801,
    ).fit(scaler.transform(x_train), y_train)
    probability = model.predict_proba(scaler.transform(x_test))[:, 1]
    return probability, scaler, model


def choose_c(x, y, groups, candidates):
    splitter = StratifiedGroupKFold(n_splits=4, shuffle=True, random_state=20260801)
    scores: dict[float, float] = {}
    for c_value in candidates:
        fold_scores: list[float] = []
        for train_index, test_index in splitter.split(x, y, groups):
            probability, _, _ = fit_predict(x[train_index], y[train_index], x[test_index], c_value)
            fold_scores.append(float(roc_auc_score(y[test_index], probability)))
        scores[c_value] = float(np.mean(fold_scores))
    return max(candidates, key=lambda value: (scores[value], -value))


def nested_oof(x, y, groups, candidates):
    probability = np.full(len(y), np.nan, dtype=np.float64)
    selected: list[float] = []
    outer = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=20260802)
    for train_index, test_index in outer.split(x, y, groups):
        c_value = choose_c(x[train_index], y[train_index], groups[train_index], candidates)
        probability[test_index], _, _ = fit_predict(
            x[train_index], y[train_index], x[test_index], c_value
        )
        selected.append(c_value)
    if np.any(~np.isfinite(probability)):
        raise RuntimeError("Incomplete nested OOF probabilities")
    return probability, selected


def ece(y: np.ndarray, probability: np.ndarray, bins: int = 10) -> float:
    total = 0.0
    edges = np.linspace(0.0, 1.0, bins + 1)
    for index in range(bins):
        include = (probability >= edges[index]) & (
            probability <= edges[index + 1] if index == bins - 1 else probability < edges[index + 1]
        )
        if np.any(include):
            total += float(np.mean(include)) * abs(
                float(np.mean(y[include])) - float(np.mean(probability[include]))
            )
    return total


def classification_metrics(y: np.ndarray, probability: np.ndarray) -> dict[str, object]:
    predicted = (probability >= 0.5).astype(np.int8)
    return {
        "n": int(len(y)),
        "class_counts": {"camelid_vhh": int(np.sum(y == 1)), "human_vh": int(np.sum(y == 0))},
        "roc_auc": float(roc_auc_score(y, probability)),
        "average_precision": float(average_precision_score(y, probability)),
        "balanced_accuracy_at_0.5": float(balanced_accuracy_score(y, predicted)),
        "matthews_correlation_at_0.5": float(matthews_corrcoef(y, predicted)),
        "brier_score": float(brier_score_loss(y, probability)),
        "ece_10_bin": ece(y, probability),
    }


def conformal_sets(y_cal: np.ndarray, probability_cal: np.ndarray, probability: np.ndarray, alpha=0.10):
    nonconformity_0 = np.sort(probability_cal[y_cal == 0])
    nonconformity_1 = np.sort(1.0 - probability_cal[y_cal == 1])
    p0 = np.asarray(
        [(1 + np.sum(nonconformity_0 >= value)) / (len(nonconformity_0) + 1) for value in probability]
    )
    p1 = np.asarray(
        [(1 + np.sum(nonconformity_1 >= 1.0 - value)) / (len(nonconformity_1) + 1) for value in probability]
    )
    include0 = p0 > alpha
    include1 = p1 > alpha
    state = np.where(include1 & ~include0, "VHH_LIKE", np.where(include0 & ~include1, "HUMAN_VH_LIKE", "UNKNOWN"))
    return state, p0, p1, nonconformity_0, nonconformity_1


def conformal_metrics(y, state, p0, p1, alpha):
    include_true = np.where(y == 1, p1 > alpha, p0 > alpha)
    singleton = state != "UNKNOWN"
    singleton_correct = np.where(y == 1, state == "VHH_LIKE", state == "HUMAN_VH_LIKE")
    return {
        "alpha": alpha,
        "empirical_label_coverage": float(np.mean(include_true)),
        "singleton_decision_rate": float(np.mean(singleton)),
        "singleton_error_rate": float(np.mean(~singleton_correct[singleton])) if np.any(singleton) else None,
        "unknown_rate": float(np.mean(~singleton)),
    }


def write_predictions(path, identifiers, y, probability, state, p0, p1):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["record_id", "source_label", "vhh_domain_probability", "decision", "p_value_human_vh", "p_value_vhh"])
        for values in zip(identifiers, y, probability, state, p0, p1):
            writer.writerow([values[0], int(values[1]), f"{values[2]:.9g}", values[3], f"{values[4]:.9g}", f"{values[5]:.9g}"])


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--development-mapping", type=Path, required=True)
    parser.add_argument("--development-embeddings", type=Path, required=True)
    parser.add_argument("--development-fasta", type=Path, required=True)
    parser.add_argument("--source-ood-mapping", type=Path, required=True)
    parser.add_argument("--source-ood-embeddings", type=Path, required=True)
    parser.add_argument("--source-ood-fasta", type=Path, required=True)
    parser.add_argument("--output-root", type=Path, required=True)
    args = parser.parse_args()

    dev_ids, x_dev, y_dev = load_embeddings(args.development_mapping, args.development_embeddings)
    test_ids, x_test, y_test = load_embeddings(args.source_ood_mapping, args.source_ood_embeddings)
    groups = make_groups(x_dev, y_dev)
    candidates = [0.001, 0.01, 0.1, 1.0, 10.0, 100.0]
    oof, selected = nested_oof(x_dev, y_dev, groups, candidates)
    final_c = choose_c(x_dev, y_dev, groups, candidates)
    test_probability, scaler, model = fit_predict(x_dev, y_dev, x_test, final_c)

    descriptor_dev = sequence_descriptors(args.development_fasta, dev_ids)
    descriptor_test = sequence_descriptors(args.source_ood_fasta, test_ids)
    descriptor_oof, descriptor_selected = nested_oof(descriptor_dev, y_dev, groups, candidates)
    descriptor_c = choose_c(descriptor_dev, y_dev, groups, candidates)
    descriptor_test_probability, _, _ = fit_predict(descriptor_dev, y_dev, descriptor_test, descriptor_c)

    alpha = 0.10
    dev_state, dev_p0, dev_p1, nc0, nc1 = conformal_sets(y_dev, oof, oof, alpha)
    test_state, test_p0, test_p1, _, _ = conformal_sets(y_dev, oof, test_probability, alpha)

    output_root = args.output_root.resolve()
    output_root.mkdir(parents=True, exist_ok=True)
    write_predictions(output_root / "development_nested_oof.csv", dev_ids, y_dev, oof, dev_state, dev_p0, dev_p1)
    write_predictions(output_root / "source_ood_test_predictions.csv", test_ids, y_test, test_probability, test_state, test_p0, test_p1)

    report = {
        "schema_version": 1,
        "task": "camelid VHH source-domain versus human VH source-domain classification",
        "label_warning": "Corpus membership proxy; not experimental immunogenicity, therapeutic success, or complete nativeness.",
        "feature_source": "frozen ESM-C 600M layer 27 mean non-special-residue embedding",
        "validation": {
            "development": "nested stratified-group CV; 12 class-specific unsupervised representation clusters per class",
            "source_ood_test": "therapeutic-stage/literature/patent/structure sources; exact OAS overlaps removed",
            "development_metrics": classification_metrics(y_dev, oof),
            "source_ood_test_metrics": classification_metrics(y_test, test_probability),
            "development_conformal": conformal_metrics(y_dev, dev_state, dev_p0, dev_p1, alpha),
            "source_ood_test_conformal": conformal_metrics(y_test, test_state, test_p0, test_p1, alpha),
            "baselines": {
                "development_sequence_descriptor_logistic": classification_metrics(y_dev, descriptor_oof),
                "source_ood_sequence_descriptor_logistic": classification_metrics(y_test, descriptor_test_probability),
                "descriptor_final_c": descriptor_c,
                "descriptor_outer_selected_c": descriptor_selected,
            },
        },
        "hyperparameters": {
            "candidate_c": candidates,
            "outer_selected_c": selected,
            "final_c": final_c,
            "random_state": 20260801,
        },
        "provenance": {
            "development_mapping_sha256": sha256_file(args.development_mapping.resolve()),
            "development_embeddings_sha256": sha256_file(args.development_embeddings.resolve()),
            "source_ood_mapping_sha256": sha256_file(args.source_ood_mapping.resolve()),
            "source_ood_embeddings_sha256": sha256_file(args.source_ood_embeddings.resolve()),
            "development_fasta_sha256": sha256_file(args.development_fasta.resolve()),
            "source_ood_fasta_sha256": sha256_file(args.source_ood_fasta.resolve()),
        },
    }
    (output_root / "evaluation.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    head = {
        "schema_version": 1,
        "head_id": "esmc600m_vhh_vs_human_vh_source_domain_v1",
        "task": "vhh_source_domain_probability",
        "label_warning": report["label_warning"],
        "feature_contract": {
            "model": "ESM-C 600M",
            "checkpoint_sha256": "8ef856e1a237ee3f995442df997a962e70057faadecf38fc0c8561bd3c2f4324",
            "layer": 27,
            "pooling": "mean_non_special_residues",
            "dimension": 1152,
        },
        "model": {
            "type": "standard_scaler_logistic_regression",
            "c": final_c,
            "scaler_mean": scaler.mean_.tolist(),
            "scaler_scale": scaler.scale_.tolist(),
            "coefficient": model.coef_[0].tolist(),
            "intercept": float(model.intercept_[0]),
        },
        "three_state_decision": {
            "type": "class_conditional_empirical_conformal",
            "alpha": alpha,
            "nonconformity_human_vh": nc0.tolist(),
            "nonconformity_vhh": nc1.tolist(),
            "states": ["VHH_LIKE", "HUMAN_VH_LIKE", "UNKNOWN"],
        },
        "evaluation": report["validation"],
        "provenance": report["provenance"],
    }
    head_path = output_root / "head.json"
    head_path.write_text(json.dumps(head, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({"head": str(head_path), "head_sha256": sha256_file(head_path), "validation": report["validation"]}, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
