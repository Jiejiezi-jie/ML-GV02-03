# 分支交接索引

下表记录本次整理的远端分支快照。正式评价和报告以主分支为准，早期快照用于核对数据与代码怎样交接。

| 分支 | 已核对的提交 | 内容与在主分支的入口 |
| --- | --- | --- |
| `main` | `dc85c07` | 四维评价、必做和选做实验及后续探索的整合起点。[正式结果](../results/README.md) |
| `feat/candidate-quality-control` | `939b3bd` | 候选 QC、与训练集和参考的完全相同匹配；提交已进入主分支。[质量检查入口](../experiments/run_quality_audit.py) |
| `feat/quality-similarity` | `894f1fa` | 全局距离和域、跨膜等复核证据；该提交也是冻结评价读取的 C 侧来源。[证据交付](../results/gv02_03_c_final_handoff_member_a_v1/README.md) |
| `feat/sequence-vae` | `b12cec7` | 生成代码及冻结候选的历史交接。该分支独有的 `best.pt` 和 `last.pt` 按原字节归入[分支数据附件](../data/branch_assets/feat-sequence-vae/README.md)。 |
| `feat/v2-evaluation` | `6a54762` | 冻结评价、验收和交付集成；提交已进入主分支。[复现说明](../docs/REPRODUCIBILITY.md) |

需要核对旧版文件时，可在完整克隆中执行 `git show <提交>:<原文件路径>`。无需合并旧分支来复现当前结果。
