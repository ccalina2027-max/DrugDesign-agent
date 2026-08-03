# DrugDesign Agent VHH

这是面向单体 VHH 的可追溯多性质评估 Agent。第一版靶标固定为人
PVRIG，预期功能是阻断 PVRIG–PVRL2；阻断判定模块尚待专项调研，
当前不会输出“已阻断”的结论。

## v0.2 的设计要求

- 可替换：每个生物模型都通过统一 JSON 接口接入，替换模型不需要改
  工作流和报告格式。
- 可调参：模型参数、阈值、运行顺序和 Pareto 目标均来自
  `config/default.json`，不写死在控制代码中。
- 可追溯：保存输入与配置哈希、模型版本与参数、原始输出和每步状态。
- 显式失败：缺权重、缺许可、运行报错和未评估分别记录，不能当成通过。
- 多目标选择：使用 Pareto 分层后再做序列多样性筛选，不计算简单总分。

## Agent 由什么组成

1. 任务上下文层：确认药物类型、靶标、作用目标和分子格式。
2. 通用控制层：按配置调用模型、处理错误、汇总状态和执行选择规则；
   它本身不预测生物性质。
3. 模型工具层：ANARCII、RP3Net 等专用模型，各自返回统一
   `ToolResult`。
4. 可追溯数据层：保存运行清单、单候选结果、模型原始产物和选择报告。

更完整的数据流和职责见 `docs/ARCHITECTURE.md`。

## 当前真实状态

| 模块 | 任务 | 状态 |
|---|---|---|
| sequence_qc | 基础序列质检 | 已实测可运行 |
| ANARCII 2.0.6 | VHH 编号和 IMGT CDR | 已安装并实测 |
| Boltz-2 2.2.1 | VHH–PVRIG 复合物可信度 | 包和结构权重已校验；真实 GPU 测试见最新运行记录 |
| RP3Net 0.0.2 | E. coli 可表达概率 | EBI 官方权重已校验并真实 GPU 实测 |
| TNP | VHH 可开发性 | 源码、依赖和 4 个官方结构权重已校验并真实实测 |
| AbNatiV2 2.0.8 | VH2 人源性与 VHH2 保持 | 官方权重和对齐依赖已安装并真实实测 |
| NetMHCIIpan-4.3 | HLA-II 呈递风险 | DTU 网页后端已接入并用公开样例实测；默认禁止上传候选序列 |
| NanoBind | 亲和力范围 | 已真实 GPU 实测；仓库未检测到许可证，仅限内部科研验证 |

所有模块的技术前置检查现已通过。NetMHCIIpan 网页后端另设数据安全
开关：默认 `allow_external_sequence_upload=false`，因此普通工作流会
将该项明确记为 `SKIPPED`，不会把专利或项目候选上传到第三方服务，
也不会阻塞后面的模块。详细依据、来源和待办见
`docs/MODEL_STATUS.md`。

七模型公开示例基线运行是 `runs/20260730T121631Z-5586fbe0`。其中
Boltz-2、TNP 和 AbNatiV2 分别保留低 iPTM、PNC 红色、人源性偏低的
复核告警。随后使用 DTU 官方公开样例 Q5QFB9 完成 NetMHCIIpan 网页
后端独立验证：完整 26 HLA-II 面板运行
`netmhc-web-public-validation-20260730T142125Z`，共得到 2,288 个
肽段–等位基因组合。该结果只验证工具接入，不代表项目 VHH 的免疫原性。

当前配置的最终端到端复核是
`runs/20260730T144104Z-1ef635f1`：sequence_qc、ANARCII、RP3Net、
NanoBind 为 `PASS`；TNP、AbNatiV2、Boltz-2 为带明确原因的
`WARNING`；NetMHCIIpan 因外部上传未获授权而安全地 `SKIPPED`，
没有创建网页 Job。Pareto 使用其余 5 个真实分数维度并选择候选，
`weighted_total_score_used=false`。

## 在远程 VS Code 中查看

打开文件夹：

```text
/vepfs-mlp2/queue010/20262203012/PULSE_project/DrugDesign-agent-vhh
```

在 VS Code 终端执行：

```bash
cd /vepfs-mlp2/queue010/20262203012/PULSE_project/DrugDesign-agent-vhh
export PYTHONPATH="$PWD/src"

python3 -m drug_agent_vhh doctor --config config/default.json
python3 -m unittest discover -s tests -v
python3 -m drug_agent_vhh evaluate \
  --input examples/example_vhh.fasta \
  --config config/default.json \
  --output runs
```

当前 `doctor` 的全部技术前置检查应通过并返回零退出码。注意：
`doctor` 的 `ready=true` 只表示网页后端可调用；真正评估候选时仍受
外部上传安全开关和候选 ID 白名单控制，默认不会上传。

一次 `evaluate` 会按配置依次调用所有已就绪模型；公开示例全流程需要
数分钟，首次 Boltz-2 还会解压化学组分库。输出位于：

```text
runs/<run_id>/
  manifest.json
  candidates/<candidate_id>.json
  summary.json
  summary.csv
  selection.json
  selection.csv
```

模型原始产物位于 `data/interim/model_outputs/<run_id>/`。Pareto 只对
本轮有可比较分数的维度进行分层；缺失维度会在 `selection.json`
标为 inactive，不会用虚构值补齐，也不会产生加权总分。

## 如何替换模型或调参

- 调参数和阈值：修改 `config/default.json` 中对应模型的
  `parameters`、`thresholds`。
- 调顺序：修改 `workflow.tool_order`。
- 调 Pareto 目标和多样性：修改 `selection.objectives`、
  `minimum_sequence_distance` 和 `max_candidates`。
- 替换模型：新增一个 JSON runner，并在
  `tools/configured_model.py` 注册模型元数据；统一结果结构无需改变。

大模型环境、权重和缓存位于项目外：

```text
/vepfs-mlp2/queue010/20262203012/PULSE_model_runtime/DrugDesign-agent-vhh
```

项目内只保存配置、轻量代码和运行证据，避免把 GB 级权重混入源码。

## 科学解释边界

- Boltz-2 的复合物可信度只支持“结构是否合理”，不是绝对 Kd，也不能
  单独证明结合或阻断。
- RP3Net 对应其 E. coli 小规模可溶性表达终点，不代表所有宿主的产量。
- NetMHCIIpan 只给 HLA-II 呈递风险，不能直接下临床免疫原性结论。
- 当前 26 等位基因面板是面向全球人群的临时参考面板，不等同于针对
  特定地区或受试人群完成了覆盖率优化。
- 缺乏已知不结合 VHH，现阶段不能严谨校准 PVRIG binder 特异性。
- PVRIG–PVRL2 阻断模块仍是缺失项，后续专项调研后再确定。

完整运行说明见 `docs/RUNBOOK.md`，全过程见
`docs/PROCESS_LOG.md`。
