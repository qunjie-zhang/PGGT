"""K-mer Bagging-PU scoring for PGGT protein-coding gene classification."""

from __future__ import annotations

import hashlib
import itertools
import json
import math
from collections import Counter, defaultdict
from pathlib import Path


DNA_ALPHABET = "ACGT"
CODONS = tuple(
    "".join(bases) for bases in itertools.product(DNA_ALPHABET, repeat=3)
)
SPLIT_NAMES = ("TRAIN", "VALIDATION", "TEST")


def component_split(component_id: str) -> str:
    """Assign whole components to deterministic train/validation/test splits."""
    digest = hashlib.sha256(component_id.encode("utf-8")).digest()
    bucket = int.from_bytes(digest[:4], "big") % 10_000
    if bucket < 7_000:
        return "TRAIN"
    if bucket < 8_500:
        return "VALIDATION"
    return "TEST"


def normalized_counts(
    sequence: str,
    word_size: int,
    step: int = 3,
) -> tuple[dict[str, float], int, int]:
    counts: Counter[str] = Counter()
    valid = 0
    ambiguous = 0
    upper = sequence.upper()
    for index in range(0, len(upper) - word_size + 1, step):
        word = upper[index:index + word_size]
        if all(base in DNA_ALPHABET for base in word):
            counts[word] += 1
            valid += 1
        else:
            ambiguous += 1
    if not valid:
        return {}, 0, ambiguous
    return {word: count / valid for word, count in counts.items()}, valid, ambiguous


def gc_fraction(sequence: str) -> float:
    valid = [base for base in sequence.upper() if base in DNA_ALPHABET]
    if not valid:
        return 0.0
    return sum(base in "GC" for base in valid) / len(valid)


def entropy(profile: dict[str, float]) -> float:
    return -sum(value * math.log2(value) for value in profile.values() if value)


def cosine_similarity(
    left: dict[str, float], right: dict[str, float]
) -> float:
    if not left or not right:
        return 0.0
    numerator = sum(value * right.get(word, 0.0) for word, value in left.items())
    left_norm = math.sqrt(sum(value * value for value in left.values()))
    right_norm = math.sqrt(sum(value * value for value in right.values()))
    if not left_norm or not right_norm:
        return 0.0
    return numerator / (left_norm * right_norm)


def jensen_shannon_divergence(
    left: dict[str, float], right: dict[str, float]
) -> float:
    words = set(left) | set(right)
    divergence = 0.0
    for word in words:
        left_value = left.get(word, 0.0)
        right_value = right.get(word, 0.0)
        midpoint = (left_value + right_value) / 2.0
        if left_value:
            divergence += 0.5 * left_value * math.log2(left_value / midpoint)
        if right_value:
            divergence += 0.5 * right_value * math.log2(right_value / midpoint)
    return divergence


def mean_profile(profiles: list[dict[str, float]]) -> dict[str, float]:
    if not profiles:
        return {}
    totals: Counter[str] = Counter()
    for profile in profiles:
        totals.update(profile)
    return {word: value / len(profiles) for word, value in totals.items()}


def feature_names() -> list[str]:
    return [
        "log_cds_length",
        "gc_total",
        "gc1",
        "gc2",
        "gc3",
        "hexamer_entropy",
        "codon_entropy",
        "coding_profile_cosine",
        "coding_profile_jsd",
        *[f"codon_{codon}" for codon in CODONS],
    ]


def sequence_features(
    sequence: str,
    coding_profile: dict[str, float],
) -> tuple[list[float], dict[str, float], int]:
    hexamers, valid_hexamers, _ambiguous = normalized_counts(sequence, 6)
    codons, _valid_codons, _ambiguous_codons = normalized_counts(sequence, 3)
    positions = [sequence[index::3] for index in range(3)]
    values = [
        math.log1p(len(sequence)),
        gc_fraction(sequence),
        gc_fraction(positions[0]),
        gc_fraction(positions[1]),
        gc_fraction(positions[2]),
        entropy(hexamers),
        entropy(codons),
        cosine_similarity(hexamers, coding_profile),
        jensen_shannon_divergence(hexamers, coding_profile),
        *[codons.get(codon, 0.0) for codon in CODONS],
    ]
    return values, hexamers, valid_hexamers


def independent_positive_seed(
    record: dict[str, object],
    sequence: str,
    min_cds_length: int,
    min_hexamers: int,
) -> bool:
    """Return a positive label without consulting any legacy decision field."""
    _profile, valid_hexamers, ambiguous = normalized_counts(sequence, 6)
    return (
        str(record.get("cds_complete")) == "True"
        and str(record.get("cds_phase_complete", "True")) == "True"
        and str(record.get("pfam_status")) == "PASS"
        and len(sequence) >= min_cds_length
        and valid_hexamers >= min_hexamers
        and ambiguous == 0
    )


def _component_balanced_profile(
    candidates: list[dict[str, object]],
) -> dict[str, float]:
    by_component: defaultdict[str, list[dict[str, float]]] = defaultdict(list)
    for candidate in candidates:
        if candidate["positive"]:
            by_component[str(candidate["component_id"])].append(
                candidate["hexamers"]
            )
    return mean_profile(
        [mean_profile(profiles) for profiles in by_component.values()]
    )


def _component_transfer(
    candidates: list[dict[str, object]],
    initial_pass: set[str],
    minimum_cosine: float,
) -> set[str]:
    positives: defaultdict[str, list[dict[str, object]]] = defaultdict(list)
    for candidate in candidates:
        if str(candidate["node_id"]) in initial_pass:
            positives[str(candidate["component_id"])].append(candidate)

    rescued: set[str] = set()
    for candidate in candidates:
        node_id = str(candidate["node_id"])
        if node_id in initial_pass or not candidate["structurally_complete"]:
            continue
        anchors = positives.get(str(candidate["component_id"]), [])
        if not anchors:
            continue
        anchor_samples = {str(anchor["sample"]) for anchor in anchors}
        if anchor_samples == {str(candidate["sample"])}:
            continue
        centroid = mean_profile([anchor["hexamers"] for anchor in anchors])
        length = int(candidate["length"])
        anchor_lengths = sorted(int(anchor["length"]) for anchor in anchors)
        median_length = anchor_lengths[len(anchor_lengths) // 2]
        length_ratio = length / median_length if median_length else 0.0
        if (
            0.5 <= length_ratio <= 2.0
            and cosine_similarity(candidate["hexamers"], centroid)
            >= minimum_cosine
        ):
            rescued.add(node_id)
    return rescued


def score_with_bagging_pu(
    score_rows: list[dict[str, object]],
    cds_sequences: dict[str, str],
    output_dir: Path,
    threshold: float = 0.18,
    estimators: int = 10,
    random_seed: int = 20_261_113,
    min_cds_length: int = 90,
    min_hexamers: int = 10,
    component_cosine: float = 0.95,
) -> dict[str, object]:
    """Train a component-split Bagging-PU model and update rows in place."""
    try:
        import numpy as np
        from sklearn.linear_model import SGDClassifier
        from sklearn.preprocessing import StandardScaler
    except ImportError as error:
        raise RuntimeError(
            "scoring mode 2 requires numpy and scikit-learn"
        ) from error

    if not 0.0 <= threshold <= 1.0:
        raise ValueError("ML threshold must be between 0 and 1")
    if estimators < 1 or min_cds_length < 1 or min_hexamers < 1:
        raise ValueError("ML estimator and seed thresholds must be positive")
    if not 0.0 <= component_cosine <= 1.0:
        raise ValueError("component cosine threshold must be between 0 and 1")

    candidates: list[dict[str, object]] = []
    seed_profiles: list[dict[str, float]] = []
    for record in score_rows:
        node_id = str(record["node_id"])
        sequence = cds_sequences.get(node_id, "").upper()
        hexamers, valid_hexamers, _ambiguous = normalized_counts(sequence, 6)
        positive = independent_positive_seed(
            record, sequence, min_cds_length, min_hexamers
        )
        candidate = {
            "record": record,
            "node_id": node_id,
            "sample": record["sample"],
            "component_id": record["filtered_component_id"],
            "sequence": sequence,
            "length": len(sequence),
            "hexamers": hexamers,
            "valid_hexamers": valid_hexamers,
            "positive": positive,
            "structurally_complete": (
                str(record["cds_complete"]) == "True"
                and str(record.get("cds_phase_complete", "True")) == "True"
            ),
            "split": component_split(str(record["filtered_component_id"])),
        }
        candidates.append(candidate)
        if positive:
            seed_profiles.append(hexamers)

    positive_count = sum(bool(candidate["positive"]) for candidate in candidates)
    if not positive_count:
        raise ValueError(
            "scoring mode 2 found no independent positive seeds; provide "
            "complete CDS models with Pfam support or lower --ml-min-cds-length"
        )

    eligible = [
        candidate for candidate in candidates
        if int(candidate["valid_hexamers"]) >= min_hexamers
    ]
    if not eligible:
        raise ValueError("scoring mode 2 found no CDS with enough valid hexamers")

    labels = np.asarray(
        [1 if candidate["positive"] else 0 for candidate in eligible],
        dtype=np.uint8,
    )
    train_mask = np.asarray(
        [candidate["split"] == "TRAIN" for candidate in eligible],
        dtype=np.bool_,
    )
    split_fallback = False
    if not labels[train_mask].any() or labels[train_mask].all():
        train_mask = np.ones(len(eligible), dtype=np.bool_)
        split_fallback = True

    coding_profile = _component_balanced_profile([
        candidate for candidate, in_train in zip(eligible, train_mask) if in_train
    ])
    matrix = np.asarray(
        [
            sequence_features(str(candidate["sequence"]), coding_profile)[0]
            for candidate in eligible
        ],
        dtype=np.float32,
    )

    positive_indices = np.flatnonzero(train_mask & (labels == 1))
    unlabeled_indices = np.flatnonzero(train_mask & (labels == 0))
    score_by_node: dict[str, float] = {}
    model_rows: list[dict[str, object]] = []
    scaler = None
    if len(positive_indices) and len(unlabeled_indices):
        scaler = StandardScaler()
        scaler.fit(matrix[train_mask])
        scaler.transform(matrix, copy=False)
        generator = np.random.default_rng(random_seed)
        ensemble = np.zeros(len(eligible), dtype=np.float64)
        component_label_counts = Counter(
            (
                str(eligible[index]["component_id"]),
                int(labels[index]),
            )
            for index in np.flatnonzero(train_mask)
        )
        bag_size = len(positive_indices)
        for estimator_index in range(estimators):
            selected_positive = generator.choice(
                positive_indices, size=bag_size, replace=False
            )
            selected_unlabeled = generator.choice(
                unlabeled_indices,
                size=bag_size,
                replace=len(unlabeled_indices) < bag_size,
            )
            selected = np.concatenate((selected_positive, selected_unlabeled))
            training_labels = np.concatenate((
                np.ones(bag_size, dtype=np.uint8),
                np.zeros(bag_size, dtype=np.uint8),
            ))
            weights = np.asarray(
                [
                    1.0 / component_label_counts[
                        (str(eligible[index]["component_id"]), int(labels[index]))
                    ]
                    for index in selected
                ],
                dtype=np.float64,
            )
            weights *= len(weights) / weights.sum()
            classifier = SGDClassifier(
                loss="log_loss",
                alpha=1e-4,
                max_iter=1_000,
                tol=1e-4,
                random_state=random_seed + estimator_index,
            )
            classifier.fit(
                matrix[selected], training_labels, sample_weight=weights
            )
            ensemble += classifier.predict_proba(matrix)[:, 1]
            model_rows.append({
                "intercept": classifier.intercept_.tolist(),
                "coefficients": classifier.coef_.tolist(),
            })
        ensemble /= estimators
        score_by_node = {
            str(candidate["node_id"]): float(score)
            for candidate, score in zip(eligible, ensemble)
        }
    else:
        for candidate in eligible:
            score_by_node[str(candidate["node_id"])] = (
                1.0 if candidate["positive"] else 0.0
            )

    initial_pass = {
        str(candidate["node_id"])
        for candidate in candidates
        if candidate["positive"]
        or score_by_node.get(str(candidate["node_id"]), -1.0) >= threshold
    }
    transferred = _component_transfer(candidates, initial_pass, component_cosine)

    feature_rows: list[dict[str, object]] = []
    for candidate in candidates:
        record = candidate["record"]
        node_id = str(candidate["node_id"])
        score = score_by_node.get(node_id)
        is_seed = bool(candidate["positive"])
        is_transfer = node_id in transferred
        if is_seed:
            decision = "PASS"
            status = "REFERENCE_POSITIVE"
            reason = "INDEPENDENT_POSITIVE_SEED"
        elif score is not None and score >= threshold:
            decision = "PASS"
            status = "PU_POSITIVE_LIKE"
            reason = "PU_SCORE_MEETS_THRESHOLD"
        elif is_transfer:
            decision = "PASS"
            status = "COMPONENT_CODING_TRANSFER"
            reason = "SAME_COMPONENT_KMER_TRANSFER"
        else:
            decision = "NOCODING"
            status = "UNCERTAIN"
            reason = (
                "INSUFFICIENT_SEQUENCE_FOR_ML"
                if score is None else "PU_SCORE_BELOW_THRESHOLD"
            )
        record["decision"] = decision
        record["component_score_threshold"] = f"{threshold:.2f}"
        record["strong_coding_rescue"] = str(is_seed)
        record["decision_reason"] = reason
        record["scoring_mode"] = "2"
        record["seed_label"] = "POSITIVE" if is_seed else "UNLABELED"
        record["dataset_split"] = candidate["split"]
        record["pu_score"] = "NA" if score is None else f"{score:.8g}"
        record["pu_status"] = status
        record["component_transfer"] = str(is_transfer)
        feature_rows.append({
            "sample": candidate["sample"],
            "gene_id": record["gene_id"],
            "node_id": node_id,
            "filtered_component_id": candidate["component_id"],
            "cds_length": candidate["length"],
            "valid_hexamers": candidate["valid_hexamers"],
            "seed_label": record["seed_label"],
            "dataset_split": candidate["split"],
            "pu_score": record["pu_score"],
            "pu_status": status,
            "component_transfer": str(is_transfer),
            "decision": decision,
        })

    model = {
        "algorithm": "component-split Bagging-PU SGD logistic ensemble",
        "score_interpretation": "coding-like ranking score, not a calibrated probability",
        "threshold": threshold,
        "estimators": estimators,
        "random_seed": random_seed,
        "min_cds_length": min_cds_length,
        "min_hexamers": min_hexamers,
        "component_cosine": component_cosine,
        "feature_names": feature_names(),
        "candidate_count": len(candidates),
        "eligible_count": len(eligible),
        "positive_seed_count": positive_count,
        "component_split_fallback_all": split_fallback,
        "coding_profile_scope": "ALL_FALLBACK" if split_fallback else "TRAIN",
        "coding_profile": coding_profile,
        "scaler_mean": scaler.mean_.tolist() if scaler is not None else [],
        "scaler_scale": scaler.scale_.tolist() if scaler is not None else [],
        "ensemble": model_rows,
    }
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "10.ml_model.json").write_text(
        json.dumps(model, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    fields = list(feature_rows[0]) if feature_rows else ["sample", "gene_id"]
    with (output_dir / "11.ml_feature_scores.tsv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        import csv

        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(feature_rows)
    return model
