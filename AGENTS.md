# DrugDesign Agent VHH — Project Rules

## Scope

- 第一版对象固定为单体VHH，靶标为human PVRIG，功能目标为阻断PVRIG–PVRL2。
- 只修改`DrugDesign-agent-vhh`目录内与当前任务直接相关的文件。
- 不修改同级`affinity`、`ai4protein`、`reproductions`及其他用户文件。

## Architecture

- Python导入包名固定为`drug_agent_vhh`。
- LLM只负责任务理解、流程选择和结果解释。
- 模型执行、阈值、决策、缓存、版本和审计由确定性Python代码控制。
- 每个生物性质模型必须实现`AgentTool.evaluate(candidate, context) -> ToolResult`。
- 工具失败必须返回或记录`ERROR`，不得静默跳过。

## Data and Scientific Claims

- `data/raw`保存原始数据，不得原位清洗或覆盖。
- 清洗和标准化结果写入`data/processed`，中间产物写入`data/interim`。
- 保存来源、单位、实验格式、模型版本、参数和SHA256。
- 不得把界面置信度、代理分数或Fc二聚格式测量表述为单体VHH绝对KD。
- 无真实阴性VHH时，不得宣称已验证binder/non-binder特异性。
- 免疫原性模块只能输出风险和证据，不得声称“无免疫原性”。

## Dependencies

- 骨架阶段优先使用Python 3.11标准库。
- 下载模型、权重、数据集或安装依赖前，必须说明来源、位置、必要性、权限和风险并获得确认。
- 大型模型和权重放在项目外独立、可清理的位置，通过配置引用。

## Verification

- 修改后至少运行最相关的单元测试。
- 基础测试命令：

  ```bash
  export PYTHONPATH="$PWD/src"
  python3 -m unittest discover -s tests -v
  ```

- 最小运行验证：

  ```bash
  export PYTHONPATH="$PWD/src"
  python3 -m drug_agent_vhh doctor
  python3 -m drug_agent_vhh evaluate \
    --input examples/example_vhh.fasta \
    --config config/default.json \
    --output runs
  ```

- 未执行的lint、类型检查、模型验证或湿实验验证必须明确报告。

## Git and Deletion

- 未经用户要求，不创建分支、不暂存、不提交、不推送、不创建PR。
- 不永久删除文件；候选清理项必须先列出并获得用户确认。
