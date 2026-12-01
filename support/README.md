# GV02-03 交付入口

本阶段整理数据、代码和支撑材料。正式结果以 `main` 上的冻结版本为准，代码和证据按 data、src、support 归类。运行原命令前先按下方说明还原原目录。

| 分类 | 查看位置 |
| --- | --- |
| 数据 | [data/](../data/README.md)：来源、冻结候选、处理后的参考与分池；[models/](../data/models/) 和 [references/](../data/references/README.md)：模型与参考材料 |
| 代码 | [src/](../src/)：评价模块；[experiments/](../src/experiments/)：运行入口；[preprocessing/](../src/preprocessing/)：预处理；[configs/](../src/configs/) 和 [tests/](../src/tests/)：配置和测试 |
| 支撑材料 | [results/](results/README.md)：逐条结果、图表及验收记录；[复现与版本管理](docs/REPRODUCIBILITY.md)；[课程要求](docs/COURSE_REQUIREMENTS.md) |
| 分支来源 | [分支交接索引](BRANCHES.md)：各分支保留的工作、正式入口和独有资产 |

## 按任务找证据

| 研究内容 | 报告与证据 |
| --- | --- |
| 必做 1–4、选做 7 | [正式评价结果](results/gv02_03_v2/d_evaluation_member_a_v1/)：相关矩阵、九份筛选名单、逐维消融、权重和门槛扰动、随机对照 |
| 选做 6 | [Pareto 前沿专项结果](results/gv02_03_v2/pareto_analysis_member_a_v1/EXPERIMENT_6_REPORT.md) |
| 自定义评分 | [组成一致性](results/gv02_03_v2/exploration_member_a_v1/EXPLORATION_REPORT.md)、[局部二级结构评分](results/gv02_03_v2/structure_pilot_s4pred/REPORT.md) |
| 覆盖率与名单优化 | [轮转去冗余](results/gv02_03_v2/round_robin_dedup_member_a_v1/README.md)、[最多替换两条](results/gv02_03_v2/coverage_repair/README.md) |
| 双指标权重 | [权重稳定区间及单指标替代](results/gv02_03_v2/weight_region/README.md) |
| 配对门槛 | [稳定区间与换榜证据](reports/配对门槛换榜_答辩讲解.md) |
| 参考库更新 | [增补、撤簇与名单复核](results/gv02_03_v2/reference_update_member_a_v1/REFERENCE_UPDATE_REPORT.md) |

完整克隆后，按[根目录的复现步骤](../README.md#复现)运行。支撑材料中保留的原 README、配置示例和历史报告使用原仓库路径，应在还原后的目录执行其中的命令。仓库历史本身保存分支来源，使用 Git 查看对应提交即可。
