#!/usr/bin/env python3
"""Run four exploratory analyses of the frozen V2 screening release (NumPy only)."""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import platform
import subprocess
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from gv_eval.exploration_common import BASE_WEIGHTS, K, METRICS, number, rank
from gv_eval.exploration_composition import custom_dimension
from gv_eval.exploration_coverage import coverage_analysis
from gv_eval.exploration_thresholds import threshold_analysis
from gv_eval.exploration_weights import redundancy_analysis
from gv_eval.io import read_fasta

V2 = ROOT / "results/gv02_03_v2"
RELEASE = V2 / "d_evaluation_member_a_v1"
C_BASE = "results/gv02_03_c_handoff_member_a_v1"
B_SCORES = "results/gv02_03_v2/vae_member_a_v1/scoring"
STRATEGIES = ("weighted_sum", "pareto", "dimension_round_robin")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def checked(data, expected, label):
    if sha(data) != expected:
        raise ValueError(f"SHA-256 mismatch: {label}")
    return data


def tsv(data):
    return list(csv.DictReader(io.StringIO(data.decode("utf-8")), delimiter="\t"))


def indexed(rows):
    result = {row["sequence_id"]: row for row in rows}
    if len(result) != len(rows) or "" in result:
        raise ValueError("Missing or duplicate candidate ID")
    return result


def write_tsv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def report_text(data, novelty_edges):
    metric_rows = data["custom_metric_scores"]
    correlations = data["custom_metric_correlations"]
    custom = [row for row in data["custom_metric_comparison"] if row["budget"] == K]
    coverage = data["coverage_summary"][1:]
    bands = data["coverage_by_novelty"][:3]
    cover_sensitivity = data["coverage_stratification_sensitivity"]
    matched = [r for r in data["coverage_matched_summary"] if r["scheme"] == "novelty_quintile_x_length_tercile"]
    concentration = data["coverage_missing_concentration"]
    reasons = data["coverage_unresolved_reasons"]
    redundancy = [row for row in data["redundancy_summary"] if row["budget"] == K]
    threshold = data["threshold_summary"]
    worst = min(threshold, key=lambda row: (row["top20_jaccard"], -row["top20_lost_ineligible"]))
    most_reordered = min(threshold, key=lambda row: row["common_rank_spearman"])
    plateau = data["threshold_plateau"][0]
    counterfactuals = data["threshold_counterfactuals"]
    eligibility_counterfactuals = [r for r in counterfactuals if r["variant"] == "eligibility_only"]
    rescore_counterfactuals = [r for r in counterfactuals if r["variant"] == "rescore_only"]
    sweep = [r for r in data["redundancy_equal_perturbation"] if r["budget"] == K]

    def table(headers, rows):
        return "\n".join(["| " + " | ".join(headers) + " |",
                          "| " + " | ".join(["---"] * len(headers)) + " |",
                          *["| " + " | ".join(map(str, row)) + " |" for row in rows]])

    def pp(value):
        return f"{100 * value:+.2f}"

    def pct(value):
        return f"{value:.2%}"

    full = custom[0]
    main = next(row for row in custom if row["scale"] == "percentile" and row["new_weight"] == 0.10)
    raw = next(row for row in custom if row["scale"] == "raw" and row["new_weight"] == 0.10)
    reference = next(row for row in custom if row["scale"] == "reference_calibrated" and row["new_weight"] == 0.10)
    training = next(row for row in custom if row["scale"] == "training_calibrated" and row["new_weight"] == 0.10)
    curve = data["custom_metric_tradeoff_curve"]
    weights = sorted({r["new_weight"] for r in curve})
    acceptable = [w for w in weights if all(r["novelty_retained"] >= 0.95 for r in curve if r["new_weight"] == w)]
    conservative_weight = max(acceptable)
    example = next(r for r in curve if r["scale"] == "reference_calibrated" and r["new_weight"] == conservative_weight)
    mix_gaps = [-row["mix_contribution"] * 100 for row in cover_sensitivity]
    replaced = [K - r["overlap"] for r in redundancy]
    warning_count = sum(row["existing_qc_warning"] == "True" for row in metric_rows)
    report = f"""# GV02-03 四项探索分析

基于原发布的 1,000 条候选、147 条家族主池和 114 条正式排名池。本报告包含一项自定义评价维度和三个自拟研究问题，属于同一冻结批次的探索性分析。原四维正式结果与课程选做 6、7 保持原版本。

**答辩顺序：**先讲如何为新指标选择权重，再讲匹配对照识别了什么，最后用等幅调权和门槛反事实回答「哪些变化真的会换榜」。答辩图 A–D 与下面四节一一对应。

## 1. 自定义维度：组成参考一致性

**可讲结论：第五维提供的是可量化的偏好。可以在明确保留多少新颖性的前提下选择权重。**

将候选的氨基酸频率与冻结 QC 参考平均频率的 Jensen–Shannon 散度（log₂）记为 JSD。重算候选 JSD 并与冻结 QC 逐条核对。除原始分数 1 − JSD、候选池内百分位外，再用 346 条天然参考校准。每条参考和其他参考的平均组成比较，避免把自身放入参照均值；候选与完整参照均值比较。分数是参考留一散度中高于候选散度的比例（并列计半）。另用其中 277 条训练参考重做校准，检查参照集缩小后的变化。两套参考有重叠，结果属于敏感性检查。原有组成 QC 在 114 条中有 {warning_count} 条警告，连续维度仍能区分候选。它与 QC 使用同源证据，衡量组成相似性，不能验证功能。

{table(["原有指标", "Pearson", "Spearman"], [(r["metric"], f'{r["pearson_raw"]:.3f}', f'{r["spearman_raw"]:.3f}') for r in correlations])}

固定池和预算，原四项平分剩余权重，比较第五维权重 5%、10%、20%。候选池百分位扩大了原本较窄的间隔。参考校准提供一个可带到其他候选批次的比较尺度，条件是参考集和评分规则固定。

{table(["Top-20 方案", "权重", "重合条数", "Jaccard", "新颖性均值", "原始组成一致性均值"], [(r["scale"], pct(r["new_weight"]), r["overlap"], f'{r["jaccard"]:.3f}', f'{r["mean_novelty_score"]:.4f}', f'{r["mean_composition_similarity"]:.4f}') for r in custom])}

同为 10% 权重，原始尺度保留 {raw["overlap"]}/20 条，候选池百分位保留 {main["overlap"]}/20 条，两套参考校准都保留 {reference["overlap"]}/20 条；参考和训练子集校准的新颖性均值分别为 {reference["mean_novelty_score"]:.4f} 和 {training["mean_novelty_score"]:.4f}。如果下游事先规定「至少保留原名单平均新颖性的 95%」，在 0–20%、步长 1 个百分点的网格上，两套校准都通过限制的最高权重为 **{pct(conservative_weight)}**。此时全参考的平均组成适配分由 {full["mean_reference_fit"]:.3f} 升至 {example["mean_reference_fit"]:.3f}，保留 {pct(example["novelty_retained"])} 的原平均新颖性。这是用现有批次示范权重如何随业务约束确定，95% 是示例条件。

## 2. 为什么三种策略的配对覆盖率低于随机？

**轮转名单的覆盖率为 78.42%，比同新颖性、同长度分档人数下的精确期望低 5.92 个百分点，仍落在匹配抽样的中央 95% 范围内。** 补充实验固定 20 个名额，保留 18 名原成员和原平均新颖性下限，可靠配对从 149/190 增至 167/190。这说明本批次的成员搭配有改善空间。[精确匹配期望](../coverage_attribution/exact_matched.tsv) · [换人约束与结果](../coverage_repair/README.md)

使用正式 Top-20 名单、114 条候选的全部 6,441 对状态和固定种子重建的 1,000 份随机名单。每份随机名单有 190 对，逐次核对重建覆盖率与发布表一致。随机名单覆盖率均值为 **{pct(coverage[0]["random_mean"])}**，中央 95% 的抽样范围为 {pct(coverage[0]["random_p025"])}–{pct(coverage[0]["random_p975"])}。该范围描述固定池中随机名单的波动。

把一对候选的新颖性均值按全池分位点 {novelty_edges[0]:.4f}、{novelty_edges[1]:.4f} 分为低、中、高三档，全池三档配对覆盖率为 **{" / ".join(pct(r["pool_band_coverage"]) for r in bands)}**。以各策略档位构成和全池分档覆盖率做标准化，将其与全池覆盖率的差拆成「档位构成」和「档内剩余差异」。两项相加等于总差，属于描述性分解。不同配对可共享候选，不能当作独立观测。

{table(["策略", "实际覆盖", "按新颖性构成预期", "构成差（百分点）", "档内差（百分点）"], [(r["strategy"], pct(r["coverage"]), pct(r["expected_from_novelty_mix"]), pp(r["novelty_mix_contribution"]), pp(r["within_band_residual"])) for r in coverage])}

{table(["策略", "未解析原因", "对数", "占全部配对"], [(r["strategy"], r["reason"], r["count"], pct(r["fraction_of_all_pairs"])) for r in reasons if r["strategy"] != "uniform_pair_expectation"])}

作为分档敏感性检查，再用五分位、十分位，以及新颖性三档 × 相对长度差三档标准化。相对长度差定义为 1 − 短序列长度 / 长序列长度。下表给出四种分档下的构成差与档内剩余差异。

{table(["分档", "策略", "构成差（百分点）", "档内差（百分点）"], [(r["stratification"], r["strategy"], pp(r["mix_contribution"]), pp(r["within_stratum_residual"])) for r in cover_sensitivity])}

四种分档的构成差均为负，幅度为 {min(mix_gaps):.2f}–{max(mix_gaps):.2f} 个百分点。档内剩余差异对分档更敏感，Pareto 在十分位分档下会变号。按逐对比对记录，三份策略名单中未解析对均触发至少一侧的比对覆盖门槛。这些结果支持「高新颖性组合在名单中富集，且在同池中更难得到可靠比对」的解释，无法建立因果关系。

再按**候选**新颖性五档 × 长度三档匹配：每个策略保留原名单的分档人数，从同一 114 条池在各档内无放回抽 1,000 份等预算名单。两个维度匹配控制的是名单构成，仍允许名单内部配对结构不同。结果如下，括号中的区间描述匹配抽样的波动。

{table(["策略", "实际", "匹配均值（中央 95%）", "实际减匹配（百分点）", "最差三条涉及的缺失配对"], [(r["strategy"], pct(r["observed"]), f'{pct(r["matched_mean"])}（{pct(r["p025"])}–{pct(r["p975"])}）', pp(r["difference_observed_minus_matched"]), f'{c["missing_pairs_touching_three_lowest_coverage"]}/{c["missing_pairs"]}') for r, c in zip(matched, concentration)])}

上表 1,000 份匹配轮转名单的抽样均值是 84.48%，中央 95% 范围为 77.89%–91.05%。补充实验对同一匹配规则下的所有可能名单计算期望，得到 84.34%。78.42% 在匹配名单间的波动范围内，凭这一差距无法认定轮转规则导致覆盖率显著下降。优先审阅名单中覆盖率最低的三条，能检查到约六成未解析配对。对匹配名单应用同样的选三条规则，三种策略的实际集中度都在对应的中央 95% 范围内。这支持把它作为复核优先级，并不支持集中度异常的说法。实际使用时可查看 `coverage_candidate_risk.tsv` 的池内和名单内覆盖率，判断问题集中在哪些候选和组合。

## 3. 新颖性和独特性高度相关，能否互相替代并保住同一份 Top-20？

**在当前 114 条候选中，替代有方向。** 以四维等权的 20 名入选者为基准，让约束与保守性平分剩余权重。独特性权重取零时，可以找到保留全部成员的新颖性权重。新颖性权重取零时，独特性的全部可行权重都至少换掉一名成员。[单指标替代检验](../weight_region/single_metric.tsv)

新颖性衡量到最近天然参考的距离，独特性衡量到候选池其他条目的平均已解析距离。在这批候选中，两项分数的 Spearman 相关系数为 0.9694。要检验高相关能否保住相同的入选者，先固定约束和保守性各 25%，把余下 50% 均分或全部给其中一项。另把后两项的合计权重降至 25%，约束和保守性均分释放的权重，检验共同偏好的敏感性。使用原分数尺度、相同候选和 ID 并列处理。

{table(["Top-20 方案", "与原名单重合", "Jaccard", "全排名 Spearman", "约束均值", "新颖性均值", "独特性均值"], [(r["variant"], r["overlap"], f'{r["jaccard"]:.3f}', f'{r["full_rank_spearman"]:.4f}', f'{r["mean_constraint_score"]:.4f}', f'{r["mean_novelty_score"]:.4f}', f'{r["mean_uniqueness_score"]:.4f}') for r in redundancy])}

固定 50% 总权重时，全部分给新颖性会换 {replaced[1]} 名，全部分给独特性会换 {replaced[2]} 名。两项均分且合计降至 25% 时会换 {replaced[3]} 名。这几个点只检验特定权重，还需检查两项合计权重可以调整时能否保住全部 20 名成员。

为比较同等扰动幅度，从原四维各 25% 出发，以 1 个百分点为步长移动最多 25 个百分点。组内移动时原两项之间转移，跨组时由两组各自均分变化；每个步长四权重绝对变化量之和均为移动量的两倍。

{table(["调权方向", "Top-20 首次换榜（网格）", "移动 10 个百分点时替换条数", "移动 25 个百分点时替换条数"], [
    (label, pct(first["weight_mass_moved"]) if first else "未换榜",
     K - next(r["overlap"] for r in group if r["weight_mass_moved"] == 0.10), K - group[-1]["overlap"])
    for label in ("shift_to_novelty", "shift_to_uniqueness", "raise_block", "lower_block")
    for group in [[r for r in sweep if r["direction"] == label]]
    for first in [next((r for r in group if r["overlap"] < K), None)]
])}

补充实验用 20 名入选者与 94 名落选者的全部分数比较求出连续权重边界。把约束、保守性、新颖性、独特性设为 **27.5%、27.5%、45%、0%**，恰好保住原 20 名成员。反过来，把新颖性设为零、独特性设为 45% 时只保住 16 名，且从 0% 到 100% 都没有能保住全部成员的独特性权重。结论只针对固定排名池中的名单成员，内部名次仍可能变化。进入排名池的可靠配对门槛也仍然适用。[连续权重边界与核验](../weight_region/README.md)

## 4. 门槛如何改变资格和排名？

**可讲结论：固定默认域门槛，配对线在一个可精确计算的范围内移动，Top-20 成员完全不变。**

对 27 组原门槛组合，使用完整主池矩阵重算独特性与资格。先核对每组排名池数量和 Top-20 Jaccard 与发布表一致。对 Top-20 的退出分别统计失去排名资格、仍有资格但跌出前 20；对进入者同样区分新增资格和从原有池晋级。再只对共同候选重新编号，报告相对顺序的 Spearman 与绝对名次变化，排除因其他候选进出导致的机械位移。

{table(["可靠配对线", "排名池大小范围", "Top-20 Jaccard 范围", "失去资格退出（范围）", "仍合格但退出（范围）", "共同者 Spearman 范围"], [
    (pct(level),
     f'{min(r["ranking_count"] for r in group)}–{max(r["ranking_count"] for r in group)}',
     f'{min(r["top20_jaccard"] for r in group):.3f}–{max(r["top20_jaccard"] for r in group):.3f}',
     f'{min(r["top20_lost_ineligible"] for r in group)}–{max(r["top20_lost_ineligible"] for r in group)}',
     f'{min(r["top20_lost_reranked"] for r in group)}–{max(r["top20_lost_reranked"] for r in group)}',
     f'{min(r["common_rank_spearman"] for r in group):.4f}–{max(r["common_rank_spearman"] for r in group):.4f}')
    for level in sorted({r["minimum_resolved_fraction"] for r in threshold})
    for group in [[r for r in threshold if r["minimum_resolved_fraction"] == level]]
])}

最低 Jaccard 为 **{worst["top20_jaccard"]:.3f}**。其中一组（分数倍数 {worst["score_factor"]}、域覆盖偏移 {worst["coverage_offset"]:+.1f}、配对线 {pct(worst["minimum_resolved_fraction"])}）替换了 **{worst["top20_lost_ineligible"] + worst["top20_lost_reranked"]} 条**：{worst["top20_lost_ineligible"]} 条原入选者失去资格，{worst["top20_lost_reranked"]} 条仍有资格但跌出。共同候选相对顺序变化最大的一组 Spearman 为 {most_reordered["common_rank_spearman"]:.4f}，最大相对移动 {most_reordered["common_max_abs_shift"]} 名。「仍有资格但退出」也可能由新增资格的候选挤入引起，共同候选顺序比较可进一步判断是否有原有候选相互超越。

默认 50% 门槛下，九组域门槛的 Top-20 成员均不变。对比 25% 与 75%，共同候选相对排序仍接近原排序，名单周转主要反映资格边界的变化。在答辩中可以同时报告排名池人数、名单重合及共同候选的秩相关，避免用一个 Jaccard 值代替对变化机制的解释。

做法是将「哪些候选能进排名池」和「用哪个合格池计算独特性」独立切换，形成原始、只换资格、只重评分、同时换两项四个反事实。只重评分在 **{sum(r["replacements_vs_baseline"] == 0 for r in rescore_counterfactuals)}/27** 组都保持原 Top-20；只换资格在 **{sum(r["replacements_vs_observed"] == 0 for r in eligibility_counterfactuals)}/27** 组复现实际名单。其余情形仅有一条差异。新进候选的旧分通过它到原合格池的已解析距离计算，自身配对排除。

固定默认域门槛，合格参照为 {plateau["domain_pool_size"]} 条，每条有 {plateau["possible_pairs_per_candidate"]} 个可能配对。由排在原名单边界之前的落选者和原入选者的覆盖计数，可求得不换榜区间 **({plateau["lower_boundary_resolved_pairs"]}/{plateau["possible_pairs_per_candidate"]}, {plateau["upper_boundary_resolved_pairs"]}/{plateau["possible_pairs_per_candidate"]}]**，约为 **({pct(plateau["lower_exclusive"])}, {pct(plateau["upper_inclusive"])}]**。降到下界时，原落选者 `{plateau["lower_boundary_candidate"]}` 进入名单；升过上界时，原入选者 `{plateau["upper_boundary_candidate"]}` 失去资格。上下端点及相邻数值已重新排序验证。区间适用于当前批次、默认域门槛和加权 Top-20。

## 复现与材料

答辩可按页使用 [A 第五维权衡](figures/A_composition_weight.png)、[B 匹配覆盖对照](figures/B_matched_coverage.png)、[C 等幅调权](figures/C_equal_weight_movement.png)、[D 门槛稳定区间](figures/D_threshold_window.png)，也可使用[四图总览](figures/exploration_summary.png)。

在仓库根目录使用 Python 3.11+ 和 NumPy 执行：

```bash
python experiments/run_exploration.py --output /tmp/gv-exploration-reproduction
python experiments/plot_exploration.py --source /tmp/gv-exploration-reproduction --output /tmp/gv-exploration-figures
```

绘图另需 Matplotlib。输出目录要求新建或为空。TSV 包括逐候选自定义评分、完整对照名单、随机抽样成员、配对未解析原因、27 组完整排名。清单记录输入及输出的 SHA-256、代码哈希、冻结源提交和运行环境。代码会自动核对发布名单、随机覆盖率和门槛扰动汇总。所有结论限定在原冻结批次和参考集，未引入新的结构或实验验证。
"""
    return report


def run(output):
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        raise ValueError("Output directory must be new or empty")
    release_manifest = (RELEASE / "manifest.json").read_bytes()
    published = json.loads(release_manifest)
    input_hashes = {"release/manifest.json": sha(release_manifest)}

    def release(name):
        data = checked((RELEASE / name).read_bytes(), published["output_sha256"][name], name)
        input_hashes[f"release/{name}"] = sha(data)
        return data

    def frozen(owner, name, expected=None):
        key = f"{owner}:{name}"
        data = subprocess.check_output(["git", "show", f'{published["source_commits"][owner]}:{name}'], cwd=ROOT)
        data = checked(data, expected or published["input_sha256"][key], key)
        input_hashes[key] = sha(data)
        return data

    rows = tsv(release("ranking_pool_scores.tsv"))
    ranking = indexed(rows)
    ids = np.array(list(ranking))
    values = np.array([[number(row[name]) for name in METRICS] for row in rows])
    if len(ids) < 50 or not (np.isfinite(values).all() and ((0 <= values) & (values <= 1)).all()):
        raise ValueError("Invalid ranking pool")
    top_lists = {name: [row["sequence_id"] for row in tsv(release(f"{name}_top20.tsv"))]
                 for name in STRATEGIES}
    if any(len(set(top)) != K or not set(top) <= set(ids) for top in top_lists.values()):
        raise ValueError("Released Top-20 IDs do not match ranking pool")
    if ids[rank(ids, values, BASE_WEIGHTS)[:K]].tolist() != top_lists["weighted_sum"]:
        raise ValueError("Published-score weighted baseline does not reproduce ordered Top-20")
    distance = np.load(io.BytesIO(release("ranking_distance.npy")), allow_pickle=False)
    if json.loads(release("ranking_distance_ids.json")) != ids.tolist() or distance.shape != (len(ids), len(ids)):
        raise ValueError("Ranking distance order or shape does not match released scores")
    c_manifest = json.loads(frozen("c", f"{C_BASE}/qc_similarity_manifest.json"))
    path = f"{B_SCORES}/tables/candidate_scores.tsv"
    score_table = indexed(tsv(frozen("b", path)))
    calibration = json.loads(frozen("b", f"{B_SCORES}/summary.json"))["domain_calibration"]
    pair_table = tsv(frozen("c", f"{C_BASE}/main_pairwise.tsv", c_manifest["outputs"]["main_pairwise.tsv"]))
    random_rows = tsv(release("random_baseline.tsv"))
    config = published["config"]
    if len(random_rows) != config["random_samples"] or config["primary_k"] != K:
        raise ValueError("Random baseline or primary budget differs from release")
    def frozen_fasta(spec):
        path = spec["path"]
        frozen("b", path, spec["sha256"])
        checked((ROOT / path).read_bytes(), spec["sha256"], path)
        return list(read_fasta(ROOT / path))

    reference = frozen_fasta(c_manifest["inputs"]["reference_fasta"])
    training = frozen_fasta(c_manifest["inputs"]["training_fasta"])
    candidate_path = "inputs/frozen_candidates.fasta"
    release(candidate_path)
    candidates = list(read_fasta(RELEASE / candidate_path))
    custom, custom_corr, custom_comparison, custom_lists, calibration_rows, budget_curve = custom_dimension(
        ids, values, rows, candidates, reference, training)
    lengths = np.array([int(row["length"]) for row in rows])
    (coverage, bins, reasons, random_members, coverage_sensitivity, coverage_matching,
     matched_draws, candidate_risk, concentration, novelty_edges) = coverage_analysis(
        ids, values, lengths, top_lists, distance, pair_table, random_rows, config["seed"])
    redundancy, redundancy_lists, weight_sweep = redundancy_analysis(ids, values)
    threshold, threshold_ranks, counterfactuals, plateau = threshold_analysis(
        tsv(release("candidate_audit.tsv")), score_table,
        indexed(tsv(frozen("c", f"{C_BASE}/trusted_similarity.tsv"))),
        np.load(io.BytesIO(frozen("c", f"{C_BASE}/main_distance.npy")), allow_pickle=False),
        json.loads(frozen("c", f"{C_BASE}/main_distance_ids.json")), config, calibration, ids,
        top_lists["weighted_sum"], tsv(release("threshold_coverage_sensitivity.tsv")))
    data = {
        "custom_metric_scores": custom, "custom_metric_correlations": custom_corr,
        "custom_metric_comparison": custom_comparison, "custom_metric_top_lists": custom_lists,
        "custom_metric_reference_calibration": calibration_rows, "custom_metric_tradeoff_curve": budget_curve,
        "coverage_summary": coverage, "coverage_by_novelty": bins, "coverage_unresolved_reasons": reasons,
        "coverage_random_members": random_members,
        "coverage_stratification_sensitivity": coverage_sensitivity, "coverage_matched_summary": coverage_matching,
        "coverage_matched_draws": matched_draws, "coverage_candidate_risk": candidate_risk,
        "coverage_missing_concentration": concentration, "redundancy_summary": redundancy,
        "redundancy_top_lists": redundancy_lists, "redundancy_equal_perturbation": weight_sweep,
        "threshold_summary": threshold, "threshold_ranks": threshold_ranks,
        "threshold_counterfactuals": counterfactuals, "threshold_plateau": [plateau],
    }
    report = report_text(data, novelty_edges)
    output.mkdir(parents=True, exist_ok=True)
    for name, table_rows in data.items():
        write_tsv(output / f"{name}.tsv", table_rows)
    (output / "EXPLORATION_REPORT.md").write_text(report, encoding="utf-8")
    manifest = {"source_commits": published["source_commits"], "input_sha256": input_hashes,
                "code_sha256": sha(Path(__file__).read_bytes()),
                "support_code_sha256": {path.relative_to(ROOT).as_posix(): sha(path.read_bytes())
                    for path in sorted([ROOT / "src/gv_eval/io.py",
                                        *(ROOT / "src/gv_eval").glob("exploration_*.py")])},
                "versions": {"python": platform.python_version(), "numpy": np.__version__},
                "checks": {"random_draws_reproduced": len(random_rows), "threshold_cases_reproduced": len(threshold),
                           "published_weighted_top20_reproduced": True,
                           "composition_jsd_reproduced": len(ids), "matched_draws": len(matched_draws),
                           "threshold_plateau_boundary_checks": 4},
                "output_sha256": {p.name: sha(p.read_bytes()) for p in sorted(output.iterdir())}}
    (output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {len(manifest['output_sha256'])} artifacts to {output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    run(parser.parse_args().output)
