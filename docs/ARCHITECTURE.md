# Architecture

## 四排架构

### 1. 任务与上下文层

它回答“这次任务到底是什么”：

- 药物类型：VHH
- 最终格式：单体 VHH
- 靶标：人 PVRIG
- 预期功能：阻断 PVRIG–PVRL2

FASTA 中每条序列被标准化为 `Candidate`。控制层在调用模型前把
`Candidate` 和 `TaskContext` 一起传递，防止同一个模型在靶标、宿主或
分子格式不一致时被误用。

### 2. 通用控制层

控制层不直接预测任何生物性质，由三部分组成：

- 上下文与注册表：检查配置，按 `workflow.tool_order` 找到对应工具。
- 确定性执行引擎：调用工具、设置超时、隔离产物、捕获错误并决定是否
  继续。相同输入、配置和版本可复核。
- 决策与选择引擎：汇总 `PASS / WARNING / FAIL / ERROR / SKIPPED`；
  对完整多维结果做 Pareto 分层，再用编辑距离保留序列多样性。

模型、参数、阈值和顺序都从配置读取。以后可以加入 LLM 帮助理解任务
和解释结果，但 LLM 不直接改阈值或代替生物模型打分。

### 3. 模型工具层

每个生物模型都实现：

```python
evaluate(candidate, context) -> ToolResult
```

`ConfiguredModelTool` 把候选和配置写成请求 JSON，使用对应隔离环境运行
runner，再读取响应 JSON。统一结果包含模型名和版本、阶段、状态、分数、
风险、证据、产物、说明和耗时。

因此替换模型只需要替换 runner 和配置，工作流、追踪与报告代码保持
不变。缺权重、缺许可或未完成验证的工具会显式返回 `SKIPPED`。

### 4. 可追溯数据层

每次运行生成唯一 `run_id`：

```text
runs/<run_id>/
  manifest.json
  candidates/<candidate_id>.json
  summary.json
  summary.csv
  selection.json
  selection.csv

data/interim/model_outputs/<run_id>/<model>/<candidate>/
  request.json
  response.json
  模型原始产物
```

`manifest.json` 保存输入和配置 SHA256、Python 版本、任务上下文和流程
版本。单候选 JSON 保存全部 `ToolResult`。runner、候选序列和已知模型
文件记录版本或 SHA256；尚未取得的权重明确标为缺失。

原始数据位于 `data/raw`，不修改。PVRIG 41–172 胞外构建体位于
`data/processed/targets`，旁边的 provenance JSON 记录原始 FASTA
摘要、截取范围、映射证据和新序列摘要。

## 数据流

```text
任务上下文 + FASTA + 配置
          |
          v
上下文检查 -> 确定性编排 -> 决策/Pareto/多样性
                    |
                    v
          统一模型工具接口
                    |
                    v
      隔离模型环境与原始模型输出
                    |
                    v
       manifest + 候选报告 + 选择报告
```

## 当前决策含义

- 任一工具 `FAIL`：候选为 `FAIL`。
- 无 `FAIL` 但存在 `ERROR`：候选为 `ERROR`。
- 无以上状态但存在 `WARNING`：候选为 `WARNING`。
- 全部工具 `SKIPPED`：候选为 `SKIPPED`。
- 至少一个工具 `PASS` 且其余为 `PASS` 或 `SKIPPED`：候选为 `PASS`。

这是执行状态，不是药物有效性的最终结论。`SKIPPED` 永远不当作性质
通过。

## Pareto 与缺失分数

选择器不计算加权总分。一个候选被另一个候选在所有活动维度上都不差、
并至少一个维度更好时，才会被支配。先按非支配前沿分层，再在同一层中
优先选择与已选序列距离更远的候选。

- 某维度所有候选均无分数：该维度标记为模型级不活动。
- 某维度已有分数但个别候选缺失：缺失候选不参加本轮 Pareto，并记录
  `missing_active_objective_scores`，不能让一次失败使整个维度被忽略。
- `FAIL` 或 `ERROR` 候选作为硬排除项，不参加 Pareto。

当前尚无完整性质维度，选择报告会返回空集合；这是一种诚实的未决状态。
