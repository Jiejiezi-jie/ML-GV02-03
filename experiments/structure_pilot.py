"""Map frozen sequences to 7R1C and evaluate a NetSurfP reference export offline."""
import argparse
import csv
import json
import math
import statistics
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from gv_eval.io import read_fasta, sha256_file, write_json, write_tsv
from gv_eval.similarity import SimilarityConfig, _aligner

CONFIG_PATH = Path(__file__).with_name("gvpa_structure_pilot.json")
INPUTS = {
    "natural_holdout": ROOT / "data/processed/gv02_03_v2/member_b_handoff/development_split/test.fasta",
    "ranking_pool": ROOT / "results/gv02_03_v2/d_evaluation_member_a_v1/ranking_pool.fasta",
}


def preflight(sequence, segments):
    rows, summary = [], {}
    aligner = _aligner(SimilarityConfig())
    for panel, path in INPUTS.items():
        panel_rows = []
        for record in read_fasta(path):
            alignment = aligner.align(sequence, record.sequence)[0]
            aligned_ref, aligned_query = alignment.indices
            mapping = dict(zip(aligned_ref[aligned_ref >= 0], aligned_query[aligned_ref >= 0]))
            row = {"panel": panel, "id": record.identifier}
            for name, _, start, end in segments:
                mapped = sum(mapping[i] >= 0 for i in range(start - 1, end))
                row[name] = float(mapped / (end - start + 1))
            row["coverage_pass"] = all(row[seg[0]] >= 0.80 for seg in segments)
            row["identical_to_reference"] = record.sequence == sequence
            panel_rows.append(row)
        rows.extend(panel_rows)
        summary[panel] = {"size": len(panel_rows), "input_sha256": sha256_file(path),
                          "passes_mapping_coverage": sum(row["coverage_pass"] for row in panel_rows),
                          "reference_duplicates": sum(row["identical_to_reference"] for row in panel_rows)}
    return rows, summary


def reference_score(path, sequence, segments):
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        records = [{k.strip().lower(): v.strip() for k, v in row.items()} for row in reader]
    if len(records) != len(sequence):
        raise ValueError("Expected a single reference with one row per residue")
    probs = []
    for i, (row, aa) in enumerate(zip(records, sequence), 1):
        if int(row["n"]) != i or row["seq"].upper() != aa:
            raise ValueError(f"Residue mismatch at {i}")
        p = {q: float(row[f"p[q3_{q.lower()}]"]) for q in "HEC"}
        if not all(0 <= v <= 1 for v in p.values()) or not math.isclose(sum(p.values()), 1, abs_tol=.002):
            raise ValueError(f"Invalid Q3 probabilities at {i}")
        probs.append(p)
    scores = []
    for name, target, start, end in segments:
        region = probs[start - 1:end]
        hits = sum(p[target] > max(p[c] for c in p if c != target) for p in region)
        scores.append({"name": name, "target": target, "positions": len(region), "correct": hits,
                       "mean_target_probability": statistics.mean(p[target] for p in region),
                       "strict_majority": hits > len(region) / 2})
    return {"segments": scores, "passed": all(seg["strict_majority"] for seg in scores),
            "score": statistics.mean(seg["mean_target_probability"] for seg in scores),
            "raw_prediction_sha256": sha256_file(path)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--prediction", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if sha256_file(args.reference) != "0ac6f114b604ee196522151b6a84ad6470f65023a38377a64847667e45523f58":
        raise ValueError("Expected the frozen RCSB 7R1C FASTA export")
    ref, = read_fasta(args.reference)
    segments = json.loads(CONFIG_PATH.read_text())["segments_from_pdb_records_1based_inclusive"]
    rows, summary = preflight(ref.sequence, segments)
    output = {"reference_fasta_sha256": sha256_file(args.reference),
              "protocol_sha256": sha256_file(CONFIG_PATH), "mapping": summary,
              "reference_prediction": reference_score(args.prediction, ref.sequence, segments)
                                      if args.prediction else None}
    args.output.mkdir(parents=True, exist_ok=True)
    write_tsv(args.output / "mapping_coverage.tsv", rows, list(rows[0]))
    write_json(args.output / "pilot_summary.json", output)
    print(json.dumps(output, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
