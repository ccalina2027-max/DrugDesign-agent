#!/usr/bin/env python3
"""Fit an ESM-C general-protein E. coli expression transfer head."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score,
    average_precision_score,
    balanced_accuracy_score,
    brier_score_loss,
    precision_score,
    recall_score,
    roc_auc_score,
)
from sklearn.preprocessing import StandardScaler


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def load_data(mapping_path: Path, embedding_path: Path):
    rows = list(csv.DictReader(mapping_path.open("r", encoding="utf-8", newline="")))
    manifest = json.loads(embedding_path.read_text(encoding="utf-8"))
    vectors: list[np.ndarray] = []
    for row in rows:
        result = manifest["results"].get(row["record_id"])
        if not result or result.get("status") != "PASS":
            raise RuntimeError(f"Missing successful embedding for {row['record_id']}")
        with np.load(result["embedding_artifact"], allow_pickle=False) as arrays:
            vectors.append(arrays["embedding"].astype(np.float32))
    return rows, np.stack(vectors), np.asarray([int(row["label"]) for row in rows], dtype=np.int8)


def descriptors(fasta_path: Path, identifiers: list[str]) -> np.ndarray:
    records: dict[str, str] = {}
    record_id: str | None = None
    chunks: list[str] = []
    for raw_line in fasta_path.read_text(encoding="utf-8").splitlines() + [">"]:
        line = raw_line.strip()
        if line.startswith(">"):
            if record_id is not None:
                records[record_id] = "".join(chunks).upper()
            record_id = line[1:].split()[0] if len(line) > 1 else None
            chunks = []
        elif line:
            chunks.append(line)
    amino_acids = "ACDEFGHIKLMNPQRSTVWY"
    output: list[list[float]] = []
    for identifier in identifiers:
        sequence = records[identifier]
        length = len(sequence)
        output.append([sequence.count(aa) / length for aa in amino_acids] + [length / 500.0])
    return np.asarray(output, dtype=np.float32)


def fit_model(x_train, y_train, x_test, c_value):
    scaler = StandardScaler().fit(x_train)
    model = LogisticRegression(
        C=c_value,
        class_weight="balanced",
        solver="liblinear",
        max_iter=2000,
        random_state=20260801,
    ).fit(scaler.transform(x_train), y_train)
    return model.predict_proba(scaler.transform(x_test))[:, 1], scaler, model


def metrics(y, probability):
    prediction = (probability >= 0.5).astype(np.int8)
    return {
        "n": int(len(y)),
        "positive": int(np.sum(y == 1)),
        "negative": int(np.sum(y == 0)),
        "roc_auc": float(roc_auc_score(y, probability)),
        "average_precision": float(average_precision_score(y, probability)),
        "accuracy_at_0.5": float(accuracy_score(y, prediction)),
        "balanced_accuracy_at_0.5": float(balanced_accuracy_score(y, prediction)),
        "recall_at_0.5": float(recall_score(y, prediction)),
        "precision_at_0.5": float(precision_score(y, prediction, zero_division=0)),
        "brier_score": float(brier_score_loss(y, probability)),
    }


def ece(y, probability, bins=10):
    result = 0.0
    edges = np.linspace(0.0, 1.0, bins + 1)
    for index in range(bins):
        mask = (probability >= edges[index]) & (
            probability <= edges[index + 1] if index == bins - 1 else probability < edges[index + 1]
        )
        if np.any(mask):
            result += float(np.mean(mask)) * abs(float(np.mean(y[mask])) - float(np.mean(probability[mask])))
    return result


def p_values(nonconformity, values):
    return np.asarray([(1 + np.sum(nonconformity >= value)) / (len(nonconformity) + 1) for value in values])


def conformal(y_cal, p_cal, probability, alpha=0.10):
    nc0 = np.sort(p_cal[y_cal == 0])
    nc1 = np.sort(1.0 - p_cal[y_cal == 1])
    p0 = p_values(nc0, probability)
    p1 = p_values(nc1, 1.0 - probability)
    include0, include1 = p0 > alpha, p1 > alpha
    state = np.where(include1 & ~include0, "LIKELY_EXPRESSIBLE", np.where(include0 & ~include1, "LIKELY_FAILED", "UNKNOWN"))
    return state, p0, p1, nc0, nc1


def conformal_metrics(y, state, p0, p1, alpha):
    included = np.where(y == 1, p1 > alpha, p0 > alpha)
    singleton = state != "UNKNOWN"
    correct = np.where(y == 1, state == "LIKELY_EXPRESSIBLE", state == "LIKELY_FAILED")
    return {
        "empirical_label_coverage": float(np.mean(included)),
        "singleton_decision_rate": float(np.mean(singleton)),
        "singleton_error_rate": float(np.mean(~correct[singleton])) if np.any(singleton) else None,
        "unknown_rate": float(np.mean(~singleton)),
        "alpha": alpha,
    }


def write_predictions(path, rows, y, probability, state, p0, p1):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["record_id", "observed", "probability", "decision", "p_value_failed", "p_value_expressible"])
        for row, label, prob, decision, value0, value1 in zip(rows, y, probability, state, p0, p1):
            writer.writerow([row["record_id"], int(label), f"{prob:.9g}", decision, f"{value0:.9g}", f"{value1:.9g}"])


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--official-mapping", type=Path, required=True)
    parser.add_argument("--official-embeddings", type=Path, required=True)
    parser.add_argument("--official-fasta", type=Path, required=True)
    parser.add_argument("--prospective-mapping", type=Path, required=True)
    parser.add_argument("--prospective-embeddings", type=Path, required=True)
    parser.add_argument("--prospective-fasta", type=Path, required=True)
    parser.add_argument("--output-root", type=Path, required=True)
    args = parser.parse_args()

    official_rows, x, y = load_data(args.official_mapping, args.official_embeddings)
    prospective_rows, x_prospective, y_prospective = load_data(args.prospective_mapping, args.prospective_embeddings)
    split = np.asarray([row["split"] for row in official_rows])
    train = split == "TRAIN"
    validation = split == "VALIDATION"
    test = split == "TEST"
    # Deterministic, label-independent subdivision of official validation.
    validation_hash = np.asarray([int(row["sequence_sha256"][:8], 16) for row in official_rows])
    tune = validation & (validation_hash % 2 == 0)
    calibration = validation & ~tune
    for name, mask in {"train": train, "tune": tune, "calibration": calibration, "test": test}.items():
        if len(np.unique(y[mask])) != 2:
            raise RuntimeError(f"{name} does not contain both classes")

    candidates = [0.001, 0.01, 0.1, 1.0, 10.0]
    tune_auc: dict[float, float] = {}
    for c_value in candidates:
        probability, _, _ = fit_model(x[train], y[train], x[tune], c_value)
        tune_auc[c_value] = float(roc_auc_score(y[tune], probability))
    final_c = max(candidates, key=lambda value: (tune_auc[value], -value))
    calibration_probability, scaler, model = fit_model(x[train], y[train], x[calibration], final_c)
    test_probability = model.predict_proba(scaler.transform(x[test]))[:, 1]
    prospective_probability = model.predict_proba(scaler.transform(x_prospective))[:, 1]

    descriptor = descriptors(args.official_fasta, [row["record_id"] for row in official_rows])
    descriptor_prospective = descriptors(args.prospective_fasta, [row["record_id"] for row in prospective_rows])
    descriptor_tune_auc: dict[float, float] = {}
    for c_value in candidates:
        probability, _, _ = fit_model(descriptor[train], y[train], descriptor[tune], c_value)
        descriptor_tune_auc[c_value] = float(roc_auc_score(y[tune], probability))
    descriptor_c = max(candidates, key=lambda value: (descriptor_tune_auc[value], -value))
    _, descriptor_scaler, descriptor_model = fit_model(descriptor[train], y[train], descriptor[calibration], descriptor_c)
    descriptor_test = descriptor_model.predict_proba(descriptor_scaler.transform(descriptor[test]))[:, 1]
    descriptor_prospective_probability = descriptor_model.predict_proba(descriptor_scaler.transform(descriptor_prospective))[:, 1]

    rp3_prospective_probability = np.asarray([float(row["rp3_score"]) for row in prospective_rows])
    alpha = 0.10
    test_state, test_p0, test_p1, nc0, nc1 = conformal(y[calibration], calibration_probability, test_probability, alpha)
    prospective_state, prospective_p0, prospective_p1, _, _ = conformal(y[calibration], calibration_probability, prospective_probability, alpha)

    output_root = args.output_root.resolve()
    output_root.mkdir(parents=True, exist_ok=True)
    write_predictions(output_root / "official_test_predictions.csv", [r for r,m in zip(official_rows,test) if m], y[test], test_probability, test_state, test_p0, test_p1)
    write_predictions(output_root / "prospective_predictions.csv", prospective_rows, y_prospective, prospective_probability, prospective_state, prospective_p0, prospective_p1)

    report = {
        "schema_version": 1,
        "task": "general tagged-protein E. coli soluble production transfer classification",
        "target_domain_warning": "Not monomeric VHH expression-yield ground truth; cannot alone replace RP3Net for the project target domain.",
        "split_policy": {
            "train": "official TRAIN only",
            "tune": "deterministic half of official VALIDATION",
            "calibration": "other deterministic half of official VALIDATION",
            "test": "official TEST, untouched",
            "prospective": "97 prospective AZ constructs, untouched",
        },
        "counts": {"train": int(np.sum(train)), "tune": int(np.sum(tune)), "calibration": int(np.sum(calibration)), "test": int(np.sum(test)), "prospective": len(prospective_rows)},
        "validation": {
            "tune_auc_by_c": {str(key): value for key,value in tune_auc.items()},
            "official_test_metrics": {**metrics(y[test], test_probability), "ece_10_bin": ece(y[test], test_probability)},
            "prospective_metrics": {**metrics(y_prospective, prospective_probability), "ece_10_bin": ece(y_prospective, prospective_probability)},
            "official_test_conformal": conformal_metrics(y[test], test_state, test_p0, test_p1, alpha),
            "prospective_conformal": conformal_metrics(y_prospective, prospective_state, prospective_p0, prospective_p1, alpha),
            "baselines": {
                "official_test_sequence_descriptor_logistic": metrics(y[test], descriptor_test),
                "prospective_sequence_descriptor_logistic": metrics(y_prospective, descriptor_prospective_probability),
                "prospective_rp3net_ebi_score": metrics(y_prospective, rp3_prospective_probability),
                "descriptor_final_c": descriptor_c,
            },
        },
        "hyperparameters": {"candidate_c": candidates, "selected_c": final_c},
        "provenance": {
            "official_mapping_sha256": sha256_file(args.official_mapping.resolve()),
            "official_embeddings_sha256": sha256_file(args.official_embeddings.resolve()),
            "prospective_mapping_sha256": sha256_file(args.prospective_mapping.resolve()),
            "prospective_embeddings_sha256": sha256_file(args.prospective_embeddings.resolve()),
        },
    }
    (output_root / "evaluation.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    head = {
        "schema_version": 1,
        "head_id": "esmc600m_general_protein_ecoli_expression_transfer_v1",
        "task": "general_protein_ecoli_expression_probability",
        "target_domain_warning": report["target_domain_warning"],
        "feature_contract": {"model": "ESM-C 600M", "checkpoint_sha256": "8ef856e1a237ee3f995442df997a962e70057faadecf38fc0c8561bd3c2f4324", "layer": 27, "pooling": "mean_non_special_residues", "dimension": 1152},
        "model": {"type": "standard_scaler_logistic_regression", "c": final_c, "scaler_mean": scaler.mean_.tolist(), "scaler_scale": scaler.scale_.tolist(), "coefficient": model.coef_[0].tolist(), "intercept": float(model.intercept_[0])},
        "three_state_decision": {"type": "class_conditional_empirical_conformal", "alpha": alpha, "nonconformity_failed": nc0.tolist(), "nonconformity_expressible": nc1.tolist(), "states": ["LIKELY_EXPRESSIBLE", "LIKELY_FAILED", "UNKNOWN"]},
        "evaluation": report["validation"],
        "provenance": report["provenance"],
    }
    head_path = output_root / "head.json"
    head_path.write_text(json.dumps(head, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({"head": str(head_path), "head_sha256": sha256_file(head_path), "validation": report["validation"]}, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
