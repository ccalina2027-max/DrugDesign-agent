# Runbook

## 1. 打开项目

在已连接 115.190.90.101 的远程 VS Code 中打开：

```text
/vepfs-mlp2/queue010/20262203012/PULSE_project/DrugDesign-agent-vhh
```

项目没有前端页面；当前入口是 VS Code 终端和生成的 JSON/CSV 报告。

## 2. 检查环境

```bash
cd /vepfs-mlp2/queue010/20262203012/PULSE_project/DrugDesign-agent-vhh
export PYTHONPATH="$PWD/src"
python3 -m drug_agent_vhh doctor --config config/default.json
```

重点看：

- `ready: true`：环境和前置文件检查通过。
- `declared_state`：人为维护的集成状态。
- `problems`：暂停原因。
- `missing_paths`、`invalid_files`：具体缺什么。

当前 8 个模块（含 sequence_qc）的技术前置检查均应为 `ready=true`，
命令返回零退出码。NetMHCIIpan 的 `ready` 只表示网页后端可调用；
候选能否外传由独立安全开关和白名单决定。若出现其他结果，应先按
`missing_paths`、`invalid_files` 或 `problems` 排查，不建议直接运行
大批量候选。

## 3. 运行测试

```bash
export PYTHONPATH="$PWD/src"
python3 -m compileall -q src tests
python3 -m unittest discover -s tests -v
```

修改控制层、runner、阈值解析或 Pareto 逻辑后都应重新运行。

## 4. 评估序列

先用一条公开示例：

```bash
python3 -m drug_agent_vhh evaluate \
  --input examples/example_vhh.fasta \
  --config config/default.json \
  --output runs
```

再换成自己的 FASTA：

```bash
python3 -m drug_agent_vhh evaluate \
  --input /absolute/path/candidates.fasta \
  --config config/default.json \
  --output runs
```

原始候选可能来自专利和项目数据，属于敏感研究数据；不要直接上传到
第三方网页服务。当前 Boltz 配置使用空 MSA，不会上传序列；
NetMHCIIpan 默认关闭外部上传，因此会明确返回 `SKIPPED`，后续模型
仍继续执行。

## 5. 读结果

先读 `summary.csv` 看每条候选的综合执行状态，再读：

- `candidates/<id>.json`：逐模型分数、风险、证据和报错。
- `manifest.json`：输入、配置和流程版本。
- `selection.json`：活动/不活动 Pareto 维度、选择与拒绝原因。
- `data/interim/model_outputs/<run_id>/`：原始模型请求、响应和产物。

`PASS` 仅表示已经运行的工具通过。`SKIPPED` 表示没有评估，不能解释成
安全、有效或可表达。

## 6. 调整配置

先复制配置为新文件，保留旧版本以比较：

```bash
cp config/default.json config/experiment_01.json
```

然后只改新配置中的：

- `workflow.tool_order`：筛选顺序。
- `models.<name>.parameters`：模型参数。
- `models.<name>.thresholds`：告警阈值。
- `selection.objectives`：Pareto 维度与方向。
- `selection.minimum_sequence_distance`：多样性下限。
- `selection.max_candidates`：输出数量。

每次运行都会把配置路径和 SHA256 写入 manifest。

## 7. 验证 NetMHCIIpan 网页后端

仅使用项目内 DTU 官方公开样例：

```bash
export PYTHONPATH="$PWD/src"
python3 scripts/validate_netmhciipan_web_public.py --quick
```

`--quick` 只测 1 个 DR 等位基因；去掉该参数会测完整 26 面板并自动
拆成两个网页任务。脚本只在内存中放行候选 ID
`Q5QFB9_DTU_PUBLIC_SAMPLE`，不会改变默认配置中的安全开关。

如果课题组明确批准把某批候选提交到 DTU 网页，应先复制配置，再同时：

1. 把 `allow_external_sequence_upload` 改为 `true`。
2. 把获批的候选 ID 逐一加入
   `external_upload_candidate_allowlist`，不能使用通配符。
3. 先运行 1 条获批序列，检查原始输出、Job ID 和解析行数。
4. 在运行记录中写明批准范围、时间和数据类型。

没有明确批准时保持默认配置；不要为了让状态变成 `PASS` 而绕过开关。

## 8. 启用或替换模型前

不要仅把 `integration_state` 改成 `ready`。必须依次满足：

1. 从官方来源完整取得代码和权重。
2. 复核许可证与项目用途。
3. 记录版本、大小和 SHA256。
4. 在对应隔离环境用公开序列完成真实冒烟测试。
5. 核对 runner 是否正确解析原始输出和单位。
6. 再把配置状态改为 `ready`，运行 `doctor` 和全部测试。

NetMHCIIpan 网页后端已经完成公开样例实测；如需稳定、大批量或不经
第三方处理敏感序列，仍建议由课题组申请本地学术包。当前 26 HLA-II
面板只是全球人群临时参考方案。NanoBind 已完成内部科研实跑，但仓库
没有检测到许可证；不要对外再分发其源码或权重，公开或商业使用前需
联系作者确认。

## 9. 当前最优先的下一步

1. 把现有 PVRIG 阳性序列整理为 FASTA，先做不含外部上传的小批量
   端到端基线运行。
2. 由课题组决定项目序列是否允许提交 DTU 网页；若不允许或需批量运行，
   申请 NetMHCIIpan 本地学术包；同时复核 26 HLA-II 面板。
3. 专项研究 PVRIG–PVRL2 阻断模块；在方案验证前不输出“已阻断”。
4. 为缺少许可证的 NanoBind 联系作者，确认内部使用、公开和再分发范围。
5. 获得少量湿实验标签后校准阈值，而不是直接沿用通用默认值。
