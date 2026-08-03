# prepare-fasta 实现与验证记录

记录日期：2026-07-31

## 1. 任务范围

在现有 Agent 中增加 `.xlsx`/`.csv` 候选表格转 FASTA 的确定性命令：

```text
python3 -m drug_agent_vhh prepare-fasta ...
```

本次没有修改原始研究数据、模型配置、模型权重、评价顺序或 Pareto
逻辑，也没有安装或下载新依赖。

## 2. 设计选择及原因

1. 使用 Python 3.11 标准库：
   - CSV 使用 `csv`。
   - XLSX 使用 `zipfile` 和 `xml.etree.ElementTree` 读取 OOXML。
   - 原因：项目当前无第三方依赖，标准库方案不需要改变远程环境。
2. 原表只读：
   - 转换结果写入新 FASTA，不修改 XLSX/CSV。
   - 原因：保留原始数据，符合科研数据可追溯要求。
3. 默认严格失败：
   - 空 ID、空序列、非法氨基酸、重复安全 ID 会指出源行号并停止。
   - 原因：不能把问题行静默丢弃后继续形成科研结论。
4. 显式例外：
   - `--skip-invalid` 才允许跳过问题行，并把原因写入 manifest。
   - `--force` 才允许替换已有输出。
5. 自动 manifest：
   - 保存输入/输出 SHA256、格式、工作表、表头行、列名、源行号、
     原始 ID、安全 ID、序列长度和序列 SHA256。
   - manifest 不重复保存完整序列。

## 3. 修改文件

```text
src/drug_agent_vhh/prepare_fasta.py
src/drug_agent_vhh/cli.py
tests/test_prepare_fasta.py
examples/prepare_fasta_demo.csv
docs/PREPARE_FASTA.md
docs/RUNBOOK.md
docs/PREPARE_FASTA_IMPLEMENTATION.md
```

## 4. 自动测试

执行：

```bash
export PYTHONPATH="$PWD/src"
python3 -m compileall -q src tests
python3 -m unittest discover -s tests -v
```

结果：编译通过，34 项单元测试全部通过；其中新增 5 项：

1. CSV 转换和 manifest 哈希/行号追溯。
2. 不依赖第三方包读取指定名称的 XLSX 工作表。
3. 缺失工作表或列名时给出可用名称。
4. 默认拒绝非法序列，显式 `--skip-invalid` 后记录问题行。
5. 默认拒绝覆盖已有输出。

## 5. CLI 真实冒烟验证

只使用公开演示序列：

```bash
python3 -m drug_agent_vhh prepare-fasta \
  --input examples/prepare_fasta_demo.csv \
  --output data/interim/prepare_fasta_smoke/demo.fasta \
  --id-column candidate_id \
  --sequence-column sequence
```

验证结果：

```text
records_written: 2
blank_rows_ignored: 0
invalid_rows_skipped: 0
input_sha256:
5ffcf45298ff981e2f4a05dfddd33db01f3de6363462a25dc539141a1432eccb
output_sha256:
2ae1c65f89204b10422eeefcafc754997c4dec3ed5e8a0e619f68d686914da6d
```

产物：

```text
data/interim/prepare_fasta_smoke/demo.fasta
data/interim/prepare_fasta_smoke/demo.fasta.manifest.json
```

`prepare-fasta --help` 正常显示全部参数；最终 `doctor` 返回 0，
8 个现有模块均为 `ready=true`。新旧 CLI 对比确认原
`doctor/evaluate` 逻辑未改变。

## 6. 缺失与待确认

- 用户的实际 PVRIG/VHH XLSX 属于研究数据，本次没有把它上传到远程机，
  因此尚未用真实文件执行转换。
- 支持 `.xlsx` 和 `.csv`，不支持旧式 `.xls`。
- XLSX 公式单元格依赖文件中保存的缓存计算值。
- 当前转换只验证格式和标准氨基酸字符；VHH 完整性和生物性质仍由后续
  Agent 模块评价。
