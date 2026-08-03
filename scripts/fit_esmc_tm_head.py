#!/usr/bin/env python3
"""Fit and evaluate a frozen-ESM-C NanoMelt thermostability ridge head."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import pearsonr, spearmanr
from sklearn.cluster import KMeans
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def load_mapping(path: Path) -> tuple[list[str], np.ndarray]:
    ids: list[str] = []
    labels: list[float] = []
    with path.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle):
            ids.append(row["record_id"])
            labels.append(float(row["tm_c"]))
    return ids, np.asarray(labels, dtype=np.float64)


def load_embeddings(mapping_path: Path, manifest_path: Path) -> tuple[list[str], np.ndarray, np.ndarray]:
    identifiers, labels = load_mapping(mapping_path)
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    vectors: list[np.ndarray] = []
    for record_id in identifiers:
        result = manifest["results"].get(record_id)
        if not result or result.get("status") != "PASS":
            raise RuntimeError(f"Missing successful embedding for {record_id}")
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
    hydrophobic = frozenset("AILMFWVY")
    charged = frozenset("DEKR")
    aromatic = frozenset("FWY")
    vectors: list[list[float]] = []
    for identifier in identifiers:
        sequence = records.get(identifier)
        if not sequence:
            raise RuntimeError(f"Missing FASTA sequence for {identifier}")
        length = len(sequence)
        vector = [sequence.count(aa) / length for aa in amino_acids]
        vector.extend(
            [
                length / 150.0,
                sum(aa in hydrophobic for aa in sequence) / length,
                sum(aa in charged for aa in sequence) / length,
                sum(aa in aromatic for aa in sequence) / length,
                sequence.count("G") / length,
                sequence.count("P") / length,
                sequence.count("C") / length,
            ]
        )
        vectors.append(vector)
    return np.asarray(vectors, dtype=np.float64)


def metrics(y_true: np.ndarray, y_pred: np.ndarray) -> dict[str, object]:
    residual = y_pred - y_true
    true_std = float(np.std(y_true, ddof=1))
    pred_std = float(np.std(y_pred, ddof=1))
    pearson = (
        float(pearsonr(y_true, y_pred).statistic)
        if true_std > 1e-12 and pred_std > 1e-12
        else None
    )
    spearman = (
        float(spearmanr(y_true, y_pred).statistic)
        if true_std > 1e-12 and pred_std > 1e-12
        else None
    )
    return {
        "n": int(len(y_true)),
        "mae_c": float(np.mean(np.abs(residual))),
        "rmse_c": float(np.sqrt(np.mean(residual**2))),
        "pearson_r": pearson,
        "spearman_rho": spearman,
        "standard_deviation_ratio": pred_std / true_std if true_std > 1e-12 else None,
        "true_mean_c": float(np.mean(y_true)),
        "prediction_mean_c": float(np.mean(y_pred)),
    }


def fit_predict(x_train: np.ndarray, y_train: np.ndarray, x_test: np.ndarray, alpha: float):
    scaler = StandardScaler().fit(x_train)
    model = Ridge(alpha=alpha).fit(scaler.transform(x_train), y_train)
    return model.predict(scaler.transform(x_test)), scaler, model


def choose_alpha(x: np.ndarray, y: np.ndarray, groups: np.ndarray, alphas: list[float]) -> float:
    unique_groups = np.unique(groups)
    splitter = GroupKFold(n_splits=min(4, len(unique_groups)))
    mean_mae: dict[float, float] = {}
    for alpha in alphas:
        errors: list[float] = []
        for train_index, test_index in splitter.split(x, y, groups):
            prediction, _, _ = fit_predict(x[train_index], y[train_index], x[test_index], alpha)
            errors.append(float(np.mean(np.abs(prediction - y[test_index]))))
        mean_mae[alpha] = float(np.mean(errors))
    return min(alphas, key=lambda alpha: (mean_mae[alpha], alpha))


def nested_oof(x: np.ndarray, y: np.ndarray, groups: np.ndarray, alphas: list[float]):
    prediction = np.full(len(y), np.nan, dtype=np.float64)
    chosen: list[float] = []
    outer = GroupKFold(n_splits=5)
    for train_index, test_index in outer.split(x, y, groups):
        alpha = choose_alpha(x[train_index], y[train_index], groups[train_index], alphas)
        prediction[test_index], _, _ = fit_predict(
            x[train_index], y[train_index], x[test_index], alpha
        )
        chosen.append(alpha)
    if np.any(~np.isfinite(prediction)):
        raise RuntimeError("Nested OOF predictions are incomplete")
    return prediction, chosen


def conformal_quantile(residuals: np.ndarray, coverage: float) -> float:
    level = min(1.0, math.ceil((len(residuals) + 1) * coverage) / len(residuals))
    return float(np.quantile(np.abs(residuals), level, method="higher"))


def write_predictions(path: Path, identifiers: list[str], observed: np.ndarray, predicted: np.ndarray, q: float):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["record_id", "observed_tm_c", "predicted_tm_c", "pi90_low_c", "pi90_high_c"])
        for record_id, actual, estimate in zip(identifiers, observed, predicted):
            writer.writerow([record_id, f"{actual:.8g}", f"{estimate:.8g}", f"{estimate-q:.8g}", f"{estimate+q:.8g}"])


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--development-mapping", type=Path, required=True)
    parser.add_argument("--development-embeddings", type=Path, required=True)
    parser.add_argument("--development-fasta", type=Path, required=True)
    parser.add_argument("--external-mapping", type=Path, required=True)
    parser.add_argument("--external-embeddings", type=Path, required=True)
    parser.add_argument("--external-fasta", type=Path, required=True)
    parser.add_argument("--output-root", type=Path, required=True)
    args = parser.parse_args()

    dev_ids, x_dev, y_dev = load_embeddings(args.development_mapping, args.development_embeddings)
    ext_ids, x_ext, y_ext = load_embeddings(args.external_mapping, args.external_embeddings)
    if x_dev.shape[1] != 1152 or x_ext.shape[1] != 1152:
        raise RuntimeError(f"Unexpected embedding dimensions dev={x_dev.shape} external={x_ext.shape}")

    # NanoMelt used 13 sequence clusters. KMeans on frozen representations is
    # used here only to keep similar representation regions together in CV.
    groups = KMeans(n_clusters=13, random_state=20260801, n_init=20).fit_predict(x_dev)
    alphas = [0.01, 0.1, 1.0, 10.0, 100.0, 1000.0]
    oof_prediction, outer_alphas = nested_oof(x_dev, y_dev, groups, alphas)
    q90 = conformal_quantile(y_dev - oof_prediction, 0.90)
    final_alpha = choose_alpha(x_dev, y_dev, groups, alphas)
    external_prediction, scaler, model = fit_predict(x_dev, y_dev, x_ext, final_alpha)

    descriptor_dev = sequence_descriptors(args.development_fasta.resolve(), dev_ids)
    descriptor_ext = sequence_descriptors(args.external_fasta.resolve(), ext_ids)
    descriptor_oof, descriptor_outer_alphas = nested_oof(
        descriptor_dev, y_dev, groups, alphas
    )
    descriptor_alpha = choose_alpha(descriptor_dev, y_dev, groups, alphas)
    descriptor_external, _, _ = fit_predict(
        descriptor_dev, y_dev, descriptor_ext, descriptor_alpha
    )
    mean_oof = np.full(len(y_dev), np.nan, dtype=np.float64)
    for train_index, test_index in GroupKFold(n_splits=5).split(x_dev, y_dev, groups):
        mean_oof[test_index] = float(np.mean(y_dev[train_index]))
    mean_external = np.full(len(y_ext), float(np.mean(y_dev)), dtype=np.float64)

    output_root = args.output_root.resolve()
    output_root.mkdir(parents=True, exist_ok=True)
    write_predictions(output_root / "development_nested_oof.csv", dev_ids, y_dev, oof_prediction, q90)
    write_predictions(output_root / "external_test_predictions.csv", ext_ids, y_ext, external_prediction, q90)
    external_coverage = float(np.mean(np.abs(external_prediction - y_ext) <= q90))

    report = {
        "schema_version": 1,
        "task": "VHH apparent melting temperature regression",
        "scientific_scope": {
            "valid": "thermostability-related evidence for VHH candidates",
            "invalid": [
                "generic developability",
                "expression yield",
                "aggregation or colloidal stability",
                "binding affinity",
            ],
        },
        "feature_source": "frozen ESM-C 600M layer 27 mean non-special-residue embedding",
        "validation": {
            "development": "5-fold nested group CV; 13 unsupervised ESM representation clusters",
            "external": "NanoMelt 83-sequence reserved external dataset; never used for fitting or tuning",
            "development_metrics": metrics(y_dev, oof_prediction),
            "external_test_metrics": metrics(y_ext, external_prediction),
            "baselines": {
                "development_train_fold_mean": metrics(y_dev, mean_oof),
                "external_development_mean": metrics(y_ext, mean_external),
                "development_sequence_descriptor_ridge": metrics(y_dev, descriptor_oof),
                "external_sequence_descriptor_ridge": metrics(y_ext, descriptor_external),
                "sequence_descriptor_features": "20 amino-acid fractions, scaled length, hydrophobic/charged/aromatic/G/P/C fractions",
                "sequence_descriptor_final_alpha": descriptor_alpha,
                "sequence_descriptor_outer_selected_alphas": descriptor_outer_alphas,
            },
            "conformal_pi90": {
                "absolute_residual_quantile_c": q90,
                "external_coverage": external_coverage,
                "interval_width_c": 2.0 * q90,
                "calibration_source": "nested out-of-fold development residuals",
            },
        },
        "hyperparameters": {
            "candidate_alphas": alphas,
            "outer_selected_alphas": outer_alphas,
            "final_alpha": final_alpha,
            "random_state": 20260801,
        },
        "provenance": {
            "development_mapping": str(args.development_mapping.resolve()),
            "development_mapping_sha256": sha256_file(args.development_mapping.resolve()),
            "development_embeddings": str(args.development_embeddings.resolve()),
            "development_embeddings_sha256": sha256_file(args.development_embeddings.resolve()),
            "external_mapping": str(args.external_mapping.resolve()),
            "external_mapping_sha256": sha256_file(args.external_mapping.resolve()),
            "external_embeddings": str(args.external_embeddings.resolve()),
            "external_embeddings_sha256": sha256_file(args.external_embeddings.resolve()),
            "development_fasta": str(args.development_fasta.resolve()),
            "development_fasta_sha256": sha256_file(args.development_fasta.resolve()),
            "external_fasta": str(args.external_fasta.resolve()),
            "external_fasta_sha256": sha256_file(args.external_fasta.resolve()),
        },
    }
    (output_root / "evaluation.json").write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    head = {
        "schema_version": 1,
        "head_id": "esmc600m_vhh_apparent_tm_ridge_v1",
        "task": "predicted_apparent_tm_c",
        "feature_contract": {
            "model": "ESM-C 600M",
            "checkpoint_sha256": "8ef856e1a237ee3f995442df997a962e70057faadecf38fc0c8561bd3c2f4324",
            "layer": 27,
            "pooling": "mean_non_special_residues",
            "dimension": 1152,
        },
        "model": {
            "type": "standard_scaler_ridge",
            "alpha": final_alpha,
            "scaler_mean": scaler.mean_.tolist(),
            "scaler_scale": scaler.scale_.tolist(),
            "coefficient": model.coef_.tolist(),
            "intercept": float(model.intercept_),
        },
        "uncertainty": {
            "type": "symmetric_out_of_fold_conformal_absolute_residual",
            "nominal_coverage": 0.90,
            "half_width_c": q90,
            "external_observed_coverage": external_coverage,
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
