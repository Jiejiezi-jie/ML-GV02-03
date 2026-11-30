"""Offline S4PRED pilot on the frozen GvpA panels, with sequential evidence gates."""
import argparse
import csv
import json
import math
import os
import platform
import statistics
import subprocess
import sys
from pathlib import Path

import Bio
import torch
from scipy.stats import pearsonr, spearmanr
from structure_pilot import CONFIG_PATH, INPUTS, ROOT, _aligner, SimilarityConfig
from gv_eval.io import read_fasta, sha256_file, write_json, write_tsv

REFERENCE = ROOT / "results/gv02_03_v2/structure_pilot/reference_7R1C.fasta"
SEGMENTS = json.loads(CONFIG_PATH.read_text())["segments_from_pdb_records_1based_inclusive"]
METRICS = ("constraint_score", "conservation_score", "novelty_score", "uniqueness_score")
UPSTREAM = "7f309dfc9a8155efdf30113fb4cb0affb40aeb7e"


def predict(home, fasta, directory):
    directory.mkdir()
    # The pinned upstream CLI reads local checkpoints and FASTA files.
    subprocess.run([sys.executable, str(home / "run_model.py"), "--device", "cpu", "--threads", "2",
                    "--silent", "--save-files", "--save-by-idx", "--outdir", str(directory), str(fasta)],
                   check=True, cwd=home, env=dict(os.environ, TORCH_FORCE_WEIGHTS_ONLY_LOAD="1"))
    results = {}
    for index, record in enumerate(read_fasta(fasta)):
        ss2 = directory / f"s4_out_{index}.ss2"
        rows = [line.split() for line in ss2.read_text().splitlines() if line and not line.startswith("#")]
        if record.identifier in results or "".join(r[1] for r in rows) != record.sequence:
            raise ValueError("SS2 sequence or FASTA ID mismatch")
        probs = []
        for pos, (n, aa, call, c, h, e) in enumerate(rows, 1):
            p = dict(zip("CHE", map(float, (c, h, e))))
            if (int(n) != pos or call not in p or abs(sum(p.values())-1) > .002
                    or min(p.values()) < 0 or max(p.values()) > 1 or p[call] < max(p.values())):
                raise ValueError(f"Invalid prediction at {pos}")
            probs.append(p)
        results[record.identifier] = (record.sequence, probs)
    return results


def score(ref, seq, probs, aligner, controls=False):
    template, query = aligner.align(ref, seq)[0].indices
    at = {i: probs[j] for i, j in zip(template, query) if i >= 0 and j >= 0}
    segments = []
    for name, target, start, end in SEGMENTS:
        region = [at[i] for i in range(start-1, end) if i in at]
        matches = sum(p[target] > max(p[c] for c in p if c != target) for p in region)
        segments.append(dict(name=name, target=target, length=end-start+1, mapped=len(region), correct=matches,
                             mean=statistics.mean(p[target] for p in region) if region else None))
    ready = all(r["mapped"] >= .8*r["length"] for r in segments)
    value = statistics.mean(r["mean"] for r in segments) if ready else None
    deltas = []
    if controls and ready:
        first, last = SEGMENTS[0][2]-1, SEGMENTS[-1][3]-1
        width = last-first+1
        for shift in range(1, width):
            means = []
            for _, target, start, end in SEGMENTS:
                pairs = [(i, first+(i-first+shift)%width) for i in range(start-1, end)]
                diffs = [at[i][target]-at[j][target] for i,j in pairs if i in at and j in at]
                if not diffs:
                    break
                means.append(statistics.mean(diffs))
            if len(means) == len(SEGMENTS):
                deltas.append(statistics.mean(means))
        if len(deltas) != width - 1:
            raise ValueError("Shift comparison lacks aligned positions")
    return value, segments, statistics.mean(deltas) if deltas else None


def compare_rankings(scores, output):
    path = INPUTS["ranking_pool"].with_name("ranking_pool_scores.tsv")
    with path.open() as f:
        table = list(csv.DictReader(f, delimiter="\t"))
    if {r["sequence_id"] for r in table} != set(scores):
        raise ValueError("Frozen four-dimensional table does not match the FASTA")
    rows = []
    for rec in table:
        sid = rec["sequence_id"]
        if scores[sid] is None:
            continue
        orig = {m: float(rec[m]) for m in METRICS}
        rows.append(dict(sequence_id=sid, **orig, structure_score=scores[sid],
                         four_mean=statistics.mean(orig.values()),
                         five_mean=statistics.mean([*orig.values(), scores[sid]])))
    for score_key in ("four_mean", "five_mean"):
        ordered = sorted(rows, key=lambda r: (-r[score_key], r["sequence_id"]))
        for rank, rec in enumerate(ordered, 1):
            rec[score_key+"_rank"] = rank
    write_tsv(output/"rankings.tsv", rows, list(rows[0]))
    before = {r["sequence_id"] for r in rows if r["four_mean_rank"] <= 20}
    after = {r["sequence_id"] for r in rows if r["five_mean_rank"] <= 20}
    frozen_top = path.with_name("weighted_sum_top20.tsv")
    if len(rows)==len(table):
        with frozen_top.open() as f:
            if before != {r["sequence_id"] for r in csv.DictReader(f, delimiter="\t")}:
                raise ValueError("Original Top-20 does not match the released list")
    y = [r["structure_score"] for r in rows]
    return dict(scorable=len(rows), overlap=len(before & after),
                entered=sorted(after-before), left=sorted(before-after),
                top20_means={key: {m: statistics.mean(r[m] for r in rows if r["sequence_id"] in ids)
                                   for m in (*METRICS,"structure_score")}
                             for key,ids in (("four",before),("five",after))},
                correlations={m: {"pearson":float(pearsonr([r[m] for r in rows], y).statistic),
                                  "spearman":float(spearmanr([r[m] for r in rows], y).statistic)}
                              for m in METRICS}, scores_sha256=sha256_file(path))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--s4pred", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    home, out = args.s4pred.resolve(), args.output.resolve()
    version = subprocess.check_output(["git","-C",str(home),"rev-parse","HEAD"],text=True).strip()
    if version != UPSTREAM or (out.exists() and any(out.iterdir())):
        p.error("Require pinned S4PRED checkout and a new or empty output directory")
    out.mkdir(parents=True, exist_ok=True)
    ref, = read_fasta(REFERENCE)
    aligner = _aligner(SimilarityConfig())
    summary = dict(model="S4PRED", git_version=version, device="CPU", python=platform.python_version(),
                   torch=torch.__version__, biopython=Bio.__version__, protocol_hash=sha256_file(CONFIG_PATH),
                   model_hashes={p.name:sha256_file(p) for p in sorted((home/"weights").glob("weights_*.pt"))},
                   input_hashes={k:sha256_file(p) for k,p in {"reference":REFERENCE,**INPUTS}.items()})
    def save(stage):
        summary["stage"] = stage
        write_json(out/"local_summary.json",summary)

    _, probs = predict(home, REFERENCE, out/"reference_ss2")[ref.identifier]
    value, regions, _ = score(ref.sequence, ref.sequence, probs, aligner)
    summary["reference"] = dict(score=value, segments=regions,
                                passed=all(r["correct"]*2>r["length"] for r in regions))
    save("reference_gate")
    if not summary["reference"]["passed"]:
        return
    split = INPUTS["natural_holdout"].with_name("sequence_manifest.tsv")
    with split.open() as f:
        clusters = {r["sequence_id"]:r["cluster_id"] for r in csv.DictReader(f,delimiter="\t") if r["split"]=="test"}
    held = []
    for sid, (seq, probs) in predict(home,INPUTS["natural_holdout"],out/"natural_ss2").items():
        value, _, delta = score(ref.sequence,seq,probs,aligner,controls=True)
        held.append(dict(sequence_id=sid,cluster=clusters[sid],score=value,true_minus_shift=delta))
    write_tsv(out/"natural_controls.tsv",held,list(held[0]))
    delta = [r["true_minus_shift"] for r in held if r["true_minus_shift"] is not None]
    count = sum(x>0 for x in delta)
    median = statistics.median(delta) if delta else None
    summary["controls"] = dict(scorable=len(delta), total=len(held), positive=count, median_delta=median,
                               clusters=len({r["cluster"] for r in held if r["score"] is not None}),
                               passed=bool(delta) and median>0 and 2*count>len(delta))
    save("natural_control_gate")
    if not summary["controls"]["passed"]:
        return
    scores = {sid: score(ref.sequence,seq,probs,aligner)[0]
              for sid,(seq,probs) in predict(home,INPUTS["ranking_pool"],out/"candidate_ss2").items()}
    summary["candidates"] = compare_rankings(scores,out)
    save("completed")


if __name__=="__main__":
    main()
