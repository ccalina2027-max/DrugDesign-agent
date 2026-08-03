# DrugDesign Agent VHH

这是一个面向单体 VHH、human PVRIG 靶标、预期阻断 PVRIG–PVRL2 的
可追溯候选评价 Agent。当前版本的核心任务是把“更值得实验验证”的候选排在
前面，而不是在没有湿实验时宣称候选已经结合或阻断。

新版漏斗的完整说明见
[`docs/PVRIG_BINDING_FUNNEL_V1.md`](docs/PVRIG_BINDING_FUNNEL_V1.md)。

## 当前默认漏斗

```text
Sequence QC
    ↓
ANARCII：VHH 编号和 CDR
    ↓
ESM-C 600M：通用序列合理性和 OOD 风险
    ↓
TNP / NetMHCIIpan / AbNatiV2：风险注释
    ↓
Boltz-2：VHH–PVRIG 构象、表位和阻断结构代理
    ↓
NanoBind：PVRIG–VHH 亲和力范围代理
    ↓
结合／阻断优先的分层 Pareto
    ↓
序列多样性选择
```

与上一版相比：

- RP3Net 不再运行，也不参与状态汇总和 Pareto；
- ESM-C 表达迁移头已退出默认配置；
- ESM-C 只保留通用序列合理性和自然 VHH 参考 OOD 证据；
- AbNatiV2 位于最低优先级 Pareto 层；
- Boltz-2 输出增加 PVRIG–PVRL2 界面覆盖及空间竞争代理；
- 选择算法从“所有性质同级 Pareto”改为分层 Pareto。

RP3Net 运行器和配置内容仍保留，后续如有需要可以重新启用，没有永久删除。

## Agent 由什么组成

1. 任务上下文层：固定分子格式、靶标、天然配体和预期机制。
2. 通用控制层：按配置调用工具、记录错误、汇总状态和执行选择规则。
3. 模型工具层：所有模型通过统一 JSON 协议返回 `ToolResult`。
4. 可追溯数据层：保存输入／配置哈希、参数、版本、原始产物和决策轨迹。

LLM 不直接给生物性质打分。模型执行、阈值、缓存和选择由确定性 Python
代码完成。完整架构见 `docs/ARCHITECTURE.md`。

## 当前模型角色

| 模块 | 当前角色 | 技术状态 |
|---|---|---|
| Sequence QC | 基础硬检查 | 可运行 |
| ANARCII 2.0.6 | VHH 格式、编号和 CDR | 已实测 |
| ESM-C 600M | 序列合理性与 OOD 复核 | 已实测 |
| TNP | 可开发性风险 | 已实测 |
| AbNatiV2 2.0.8 | 低优先级 VH／VHH 天然性 | 已实测 |
| NetMHCIIpan-4.3 | HLA-II 呈递风险 | 网页后端已验证；默认禁止上传候选 |
| Boltz-2 2.2.1 | PVRIG 复合物可信度与阻断结构代理 | 权重已校验，代理代码已测试 |
| NanoBind | PVRIG 亲和力范围代理 | 已实测；许可证未知，仅限内部科研验证 |
| RP3Net | 保留的非活动基线 | 默认不运行 |

`doctor` 当前应报告 Sequence QC 加 7 个活动模型全部技术前置就绪。
“ready”只代表依赖和文件存在，不代表模型的科学准确性已经在本项目数据上
得到验证。

NetMHCIIpan 网页后端默认
`allow_external_sequence_upload=false`，不会把专利或项目候选自动上传到
第三方服务。没有白名单授权时该模块会明确记录为 `SKIPPED`。

## 在远程 VS Code 中运行

打开：

```text
/vepfs-mlp2/queue010/20262203012/PULSE_project/DrugDesign-agent-vhh
```

在终端执行：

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

默认配置 `config/default.json` 与命名配置
`config/pvrig_binding_v1.json` 内容一致。

XLSX 或 CSV 先使用 `prepare-fasta` 转换，见
`docs/PREPARE_FASTA.md`。

## 如何看结果

每次 `evaluate` 生成：

```text
runs/<run_id>/
  manifest.json
  candidates/<candidate_id>.json
  summary.json
  summary.csv
  selection.json
  selection.csv
```

模型原始产物保存在：

```text
data/interim/model_outputs/<run_id>/
```

重点文件：

- `manifest.json`：输入、配置哈希、模型顺序、版本和运行环境；
- `summary.csv`：适合用表格快速查看所有候选；
- `selection.json`：完整目标层、等级向量和未选择原因；
- `selection.csv`：候选、一级 Pareto 等级和完整优先级向量；
- 单候选 JSON：完整分数、flags、证据和结构文件；
- Boltz mmCIF：用于人工复核预测表位和PVRL2空间竞争。

选择结果分为selected、review_only和rejected。低界面置信度、
阻断证据不足或极端ESM-C OOD的候选会保留全部证据，但不会进入正式
Pareto候选集；详细规则见config/default.json中的
selection.review_only_flags。

## 分层选择原则

工作流不计算简单总分。

1. 第一层：PVRIG 结合／阻断代理，包括 Boltz iPTM、天然界面覆盖、
   PVRL2 空间竞争和 NanoBind 亲和力范围。
2. 第二层：TNP 可开发性和 NetMHCIIpan 风险。
3. 第三层：AbNatiV2 VH2／VHH2 天然性。
4. 最后：序列多样性。

低优先层只在高优先层等级相同时生效。第一层要求 4 个目标都产生模型范围的
有效分数；否则停止正式选择，不能退化为只按天然性或风险排序。

## 如何替换或调参

- 模型顺序：`workflow.tool_order`；
- 模型参数：`models.<key>.parameters`；
- 告警阈值：`models.<key>.thresholds`；
- 目标层：`selection.objective_tiers`；
- 多样性和数量：`minimum_sequence_distance`、`max_candidates`；
- 模型替换：增加统一 JSON runner，并在
  `tools/configured_model.py` 登记元数据。

大型环境、权重和缓存保存在项目外：

```text
/vepfs-mlp2/queue010/20262203012/PULSE_model_runtime/DrugDesign-agent-vhh
```

## 回退

修改前代码／配置存档：

```text
archives/pre_pvrig_binding_funnel_20260802T000000Z.tar.gz
```

SHA256：

```text
10b236ff2b09d1df59c045073b1e2a2587be5e148cb05df85ffa8d3e325090bd
```

恢复时先解压到独立临时目录比较，不要直接覆盖当前项目。

## 科学解释边界

- Boltz-2 iPTM支持结构合理性，不是结合实验。
- 结构界面覆盖和PVRL2空间重叠是未经标签校准的阻断代理。
- NanoBind不能替代单体VHH的BLI／SPR绝对KD。
- NetMHCIIpan只输出HLA-II呈递风险，不代表临床免疫原性。
- AbNatiV2输出天然性，不等于PVRIG靶向性或免疫原性。
- 缺少已知不结合VHH，目前不能宣称已验证binder特异性。
- 可靠终点仍需要PVRIG结合实验和PVRIG–PVRL2竞争阻断实验。
