# DrugDesign Agent VHH 运行手册

## 1. 打开项目

在已经连接远程开发机的 VS Code 中打开：

```text
/vepfs-mlp2/queue010/20262203012/PULSE_project/DrugDesign-agent-vhh
```

打开 VS Code 终端：

```bash
cd /vepfs-mlp2/queue010/20262203012/PULSE_project/DrugDesign-agent-vhh
export PYTHONPATH="$PWD/src"
```

## 2. 先做技术检查

```bash
python3 -m drug_agent_vhh doctor --config config/default.json
```

预期看到 Sequence QC 加 7 个活动模型为 `ready=true`。这只说明程序、
依赖和权重具备运行条件，不代表模型在PVRIG VHH上的科学准确性已经验证。

RP3Net不在活动模型列表。ESM-C当前没有加载表达迁移任务头。

## 3. 准备 FASTA

已有 FASTA 时，每条序列格式如下：

```text
>candidate-id
QVQLVESGG...
```

XLSX 或 CSV 使用：

```bash
python3 -m drug_agent_vhh prepare-fasta \
  --input candidates.xlsx \
  --output candidates.fasta \
  --id-column "抗体名称/编号" \
  --sequence-column "重链/VHH序列" \
  --sheet "精简原始数据"
```

转换不会覆盖原始表。输出旁边会产生清单文件，记录来源、字段、行数和哈希。
更多参数见 `PREPARE_FASTA.md`。

## 4. 运行新版漏斗

```bash
python3 -m drug_agent_vhh evaluate \
  --input candidates.fasta \
  --config config/default.json \
  --output runs
```

默认顺序：

```text
Sequence QC → ANARCII → ESM-C → TNP → AbNatiV2
→ NetMHCIIpan → Boltz-2/阻断结构代理 → NanoBind
→ 分层Pareto → 序列多样性
```

NetMHCIIpan默认禁止外部上传，因此项目候选通常会被明确记录为
`SKIPPED`。这不是通过，也不会阻止后面的本地模型运行。

## 5. 查看结果

命令结束会打印 `run_id`。打开：

```text
runs/<run_id>/
```

优先查看：

1. `summary.csv`：所有序列的状态和分数表；
2. `selection.csv`：入选候选、一级Pareto等级和完整层级向量；
3. `selection.json`：活动／缺失目标、等级和未入选原因；
4. `candidates/<id>.json`：单条序列完整证据；
5. `manifest.json`：输入、配置和运行版本；
6. `data/interim/model_outputs/<run_id>/boltz2/`：结构和原始结果。

优先级向量例如 `[1, 2, 1]`：

- 第一位：结合／阻断层；
- 第二位：可开发性／免疫原性风险层；
- 第三位：低优先级AbNatiV2天然性层。

第一位最重要，后面的层不能把第一层更差的候选提前。

另外查看selection.json中的三个列表：

- selected：正式候选；
- review_only：结果完整但关键证据低置信度，需人工复核或重跑结构；
- rejected：硬检查失败或工具错误。

低iPTM、阻断证据不足或极端ESM-C OOD会进入review_only，不会因候选
数量少而自动成为Pareto第一名。

## 6. 阻断代理状态

- `INTERFACE_COMPETITION_SUPPORTED`：结构代理同时观察到天然界面覆盖和
  PVRL2空间竞争；
- `INTERFACE_COMPETITION_REVIEW`：部分支持，需要人工看结构；
- `INTERFACE_COMPETITION_NOT_SUPPORTED`：当前构象没有观察到竞争支持；
- `INSUFFICIENT_STRUCTURAL_CONFIDENCE`：构象或参考对齐证据不足；
- `ERROR`：结构、映射或计算失败。

`SUPPORTED`仍然只是未经实验标签校准的代理，不能写成“已经阻断”。

## 7. 常见状态

- `PASS`：在当前规则下没有触发告警；
- `WARNING`：产生了结果，但存在低置信度或风险；
- `FAIL`：硬检查失败；
- `ERROR`：工具执行或证据计算失败；
- `SKIPPED`：配置、授权或前置条件不允许运行。

不要把 `WARNING` 等同于序列一定差，也不要把 `SKIPPED` 当成通过。

## 8. 调整和迭代

先复制 `config/default.json`为新的命名配置，再调整，避免直接丢失可复现性。

- 运行顺序：`workflow.tool_order`；
- 阈值：`models.<key>.thresholds`；
- 参数：`models.<key>.parameters`；
- 优先层：`selection.objective_tiers`；
- 候选数：`selection.max_candidates`；
- 多样性：`selection.minimum_sequence_distance`。

一级目标当前要求4种分数全部产生。如果Boltz-2、阻断代理或NanoBind缺少
模型范围的分数，正式选择会停止，不会退化为只按天然性排序。

完整科学说明和回退存档见 `PVRIG_BINDING_FUNNEL_V1.md`。
