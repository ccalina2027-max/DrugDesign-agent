# ESM-C 影子模式使用说明（初学者版）

本说明用于单体 VHH / PVRIG 项目。你可以把“影子模式”理解为：**ESM-C 与现有模型同时看同一批序列并写出意见，但它暂时没有投票权。** 这样能先发现它是否稳定、是否与旧模型互补，再决定以后要不要让它参与正式筛选。

> 隐私提醒：内部候选序列属于 Level 2 Sensitive。以下推理都在远程机本地完成；不要把私有 FASTA 提交到网页、远程 API 或公开仓库。

## 1. 目前有哪些配置

| 配置文件 | 会运行什么 | 什么时候用 |
|---|---|---|
| `config/default.json` | 原来的完整工作流 | 当前基线；本轮没有修改 |
| `config/esmc_shadow_only.json` | 基本序列检查 + ESM-C shadow | 快速检查 ESM-C 是否能运行 |
| `config/esmc_shadow.json` | 原模型链 + ESM-C shadow | 将来做完整漏斗旁路观察，计算会很昂贵 |
| `config/esmc_unified_comparison.json` | RP3Net、TNP、AbNatiV2 为 active；ESM-C 为 shadow | 复现本轮三个风险模块的统一比较 |

统一比较配置故意不运行 Boltz-2、NanoBind、NetMHCIIpan，所以它不是完整亲和力/阻断筛选。它的用途是公平比较 RP3Net、TNP、AbNatiV2 与 ESM-C 证据。

## 2. 先进入项目

在 VS Code 远程终端中执行：

```bash
cd /vepfs-mlp2/queue010/20262203012/PULSE_project/DrugDesign-agent-vhh
```

项目 Python 包位于 `src/`。目前不用安装成系统包，命令前加 `PYTHONPATH=src` 即可。

## 3. 第一次先做健康检查

```bash
PYTHONPATH=src python3 -m drug_agent_vhh doctor \
  --config config/esmc_unified_comparison.json
```

你主要看每个工具的：

- `ready: true`：环境、runner 和权重文件校验通过，可以调用。
- `decision_role: active`：会影响当前正式决策。
- `decision_role: shadow`：只记录，不影响正式决策。
- `problems: []`：健康检查没有发现缺失项。

健康检查通过不等于模型预测一定正确；它只说明软件和文件准备就绪。

## 4. 用公开序列跑一遍

公开集适合作为联调，因为不会暴露内部候选：

```bash
PYTHONPATH=src python3 -m drug_agent_vhh evaluate \
  --input data/raw/pvrig_source_data/sequences/public_anti_PVRIG_VHH.fasta \
  --config config/esmc_unified_comparison.json \
  --output runs/my_esmc_public_test
```

命令结束会打印一个新的 `run_directory`。每次都会创建新的时间戳目录，不覆盖旧结果。

## 5. 运行内部候选

确认公开集无全局 prepare error 后再执行：

```bash
PYTHONPATH=src python3 -m drug_agent_vhh evaluate \
  --input /vepfs-mlp2/queue010/20262203012/PULSE_project/private_inputs/PVRIG_VHH_candidates.fasta \
  --config config/esmc_unified_comparison.json \
  --output runs/my_esmc_private_test
```

TNP 需要先建 VHH 结构，通常是最慢的一步；不要因为终端暂时没有逐条日志就立即停止。实际成本与候选数、CPU 核数、GPU 状态和缓存有关。

## 6. 结果应该怎么看

假设命令返回的目录是 `RUN_DIR`：

```bash
less RUN_DIR/summary.csv
less RUN_DIR/selection.json
less RUN_DIR/manifest.json
```

各文件含义：

- `summary.csv/json`：每条候选的总体状态和各模型状态。
- `selection.json/csv`：正式 Pareto 排名、多样性过滤、入选与拒绝原因。
- `manifest.json`：输入/配置 SHA256、模型角色、耗时、prepare error 等复现实验信息。
- `candidates/<candidate_id>.json`：一条候选最完整的轨迹；包含原始序列，请按敏感数据处理。
- `data/interim/model_outputs/<run_id>/.../_batch/`：批量请求、响应和模型原始产物。

### 三种状态

- `PASS`：没有触发当前模型的警告规则；不是湿实验成功证明。
- `WARNING`：存在风险或低于软阈值；不是硬淘汰。当前 PVRIG 集上 ESM 表达迁移头域外失效，很多 ESM 结果为 WARNING。
- `ERROR`：模型没有得到可信结果，例如结构失败、编号/对齐失败或输出缺失。不能自行补成 0，也不能解释为性质差；应进入复核队列。

### 怎么确认 ESM-C 没有影响正式选择

打开 `selection.json`，检查：

```json
"active_objectives": [
  "rp3net.expression_probability",
  "therapeutic_nanobody_profiler.developability_risk_count",
  "abnativ2.vh2_nativeness",
  "abnativ2.vhh2_nativeness"
]
```

这里不应出现 `esmc_sequence_risk.*`。候选轨迹中 ESM-C 应显示：

```json
"decision_role": "shadow"
```

## 7. ESM-C 分数怎么理解

### zero-shot 基础证据

- `pll_per_residue`：序列中真实残基在 masked-marginal 条件下的平均对数概率。越高通常越像模型学到的蛋白语言，但不能当表达或亲和力。
- `vhh_plausibility_percentile`：相对自然 camelid VHH 参考集的位置。
- `vhh_embedding_ood_risk`：embedding 离自然 VHH 参考集的程度，越高越离群。
- `residue_anomaly_map`：模型最不相信的残基和位置，适合给生物学专家逐位点检查。

### 三个独立任务头

- `predicted_apparent_tm_c`：VHH apparent Tm 点估计；必须连同 `pi90_low/high` 看。本轮区间很宽，只能作辅助。
- `vhh_source_domain_probability`：更像所用 VHH 语料还是人 VH 语料。它不是免疫原性或完整人源性。
- `general_protein_ecoli_expression_transfer_probability`：从通用蛋白表达数据迁移来的概率。它不是 VHH 表达量；本项目上域外失效，不能用来淘汰序列。

三态结果中的 `UNKNOWN` 是有意设计的：说明当前证据不能安全给单一类别，不应强迫模型猜。

## 8. 复现统一分析

把下面两个目录替换成你新运行得到的真实目录：

```bash
python3 scripts/analyze_esmc_unified_comparison.py \
  --public-run runs/my_esmc_public_test/<public-run-id> \
  --private-run runs/my_esmc_private_test/<private-run-id> \
  --output research/results/my_esmc_comparison
```

脚本不会写出氨基酸序列，只写候选 ID、完整序列 SHA256、模型分数和聚合多样性。内部明细 CSV 仍属于敏感数据，不要直接发布。

本轮已生成的分析位于：

```text
research/results/esmc_shadow_v1/
```

阅读顺序建议：

1. `unified_analysis.json`：先看聚合结论。
2. `manifest.json`：核对结果文件和来源 run 哈希。
3. `public_disagreements.csv`：用公开候选理解模型分歧。
4. `private_disagreements.csv`：只在内部按需复核。

## 9. 怎么调参数或替换任务头

不要直接改 `config/default.json`。建议先复制一个有版本名的新配置，例如：

```text
config/esmc_unified_comparison_v2.json
```

可调项目包括：

- ESM `layer`、pooling、PLL batch size；改变 feature contract 后，旧任务头不可直接复用。
- TNP `ncores`；本轮设 8。
- AbNatiV2 批量 `ncpu`；本轮设 1 是为了避开官方 CLI 多进程退出卡死。
- 各 active 模型 WARNING 阈值。
- Pareto `max_candidates` 和 `minimum_sequence_distance`。

替换任务头时必须同时更新：

1. 新 artifact 路径；
2. artifact SHA256；
3. `required_files` 中的路径、大小和 SHA256；
4. head 内部 `feature_contract`；
5. 锁定测试结果和切换审批记录。

若 SHA、层号、embedding 维度或 pooling 不匹配，runner 会拒绝加载，而不是勉强预测。

## 10. 当前为什么不切换

- ESM 表达迁移头在目标域把所有 109 条 VHH 判为倾向失败，不能替换 RP3Net。
- Tm 头有一定信号，但外部 MAE 约 6.1 °C、90% 区间总宽约 30.8 °C，而且 Tm 不等于完整可开发性。
- 来源域头 benchmark 很强，但“语料来源域”不等于人源性或免疫原性。
- PVRIG 候选缺少不结合序列和逐性质湿实验标签，无法评价命中率、优质候选 recall 或误杀。

详细结果和原始网址见：

```text
research/ESMC影子模式_统一比较与切换结论_2026-08-01.md
```

## 11. 测试

代码修改后运行：

```bash
PYTHONPATH=src python3 -m unittest discover -s tests -v
```

再做健康检查和至少一次公开集真实模型联调。单元测试验证协议和决策隔离，但不能替代真实模型运行。

## 12. 回退到前 ESM 版本

完整归档位于项目同级 `archives`：

```text
/vepfs-mlp2/queue010/20262203012/PULSE_project/archives/DrugDesign-agent-vhh_pre_esmc_20260731T173311Z/
```

先只做校验：

```bash
cd /vepfs-mlp2/queue010/20262203012/PULSE_project/archives/DrugDesign-agent-vhh_pre_esmc_20260731T173311Z
sha256sum -c archive.sha256
```

详细恢复步骤见该目录 `README.md`。恢复时先解压到一个新的检查目录并运行归档中的测试/doctor；不要直接覆盖现项目。未经明确批准，不删除或覆盖当前项目、运行结果或模型环境。

## 13. 常见问题

### 为什么所有候选总体都是 WARNING？

WARNING 是软风险提示。TNP/AbNatiV2 的阈值较严格，ESM shadow 也可能给风险旗标；只要没有 active ERROR，候选仍可进入 Pareto。看 `selection.json` 而不是只看 WARNING 数量。

### 为什么有的候选是 ERROR？

常见原因是 TNP 结构未生成或 AbNatiV2 AHo 对齐失败。先看该候选 JSON 的 `flags`、`message`，再看 `_batch` 目录中的日志/`failed_sequences.fasta`。不要给它补一个假分数。

### 能否把 ESM-C 改成 active？

软件上可以，但当前科学证据不允许。必须先获得目标域标签、完成锁定外部验证、校准和 false-negative 审计，再由老师/用户审批并创建新的版本化配置。

### 后续能否更换模型或调参？

可以。模型路径、参数、阈值、角色和 Pareto 目标都由配置控制；runner 使用统一 JSON 协议。每次调整应保存新配置和新 run，不覆盖旧结果，才能公平比较。
