# GV02-03 · GvpA 候选序列的多目标评价

本项目用同一批候选比较多目标评分、筛选策略和名单稳定性。主分支按三类材料组织。

| 目录 | 内容 |
| --- | --- |
| [data/](data/) | 冻结数据集、天然参考、模型与生成分支的权重附件 |
| [src/](src/) | 评价模块、运行脚本、预处理、配置、依赖和测试 |
| [support/](support/README.md) | 必做及选做实验结果、五项探索、方法说明、分支来源 |

请通过 [逐项证据索引](support/README.md) 浏览结果。[分支交接索引](support/BRANCHES.md) 记录旧分支的用途和提交。

## 复现

先完整克隆本仓库。原脚本、冻结配置和发布清单依赖历史路径，先用标准库脚本把当前提交还原为一个独立的复现目录，再按原说明运行。

```bash
python src/restore_workspace.py ../GV02-03-repro
cd ../GV02-03-repro
python -m pip install -r requirements-frozen-v2.txt
python experiments/run_full_experiment.py --output results/reproductions/evaluation
python experiments/run_pareto_analysis.py --output results/reproductions/pareto
```

还原入口不修改现有工作区，也不会收录本地未跟踪的文件。具体依赖和验收范围见 [复现说明](support/docs/REPRODUCIBILITY.md)。
