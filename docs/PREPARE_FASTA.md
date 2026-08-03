# XLSX/CSV 转 FASTA 使用说明

这个命令把候选抗体表格转换成 Agent 可以读取的 FASTA 文件。

它只读取原始表格，不会修改表格内容。转换时会检查候选编号、氨基酸
序列和重复编号，并另外生成一份 manifest，记录来源、行号和文件哈希，
方便以后追溯。

## 1. 转换前检查表格

每一行应代表一条候选序列，至少包含两列：

| 抗体名称/编号 | 重链/VHH序列 |
|---|---|
| PVRIG-A11 | QLQLVESGGG... |
| PVRIG-A12 | EVQLVESGGG... |

注意：

- 第一列是每条候选的唯一编号。
- 第二列只填写单字母氨基酸序列。
- 序列中的空格和换行会自动去掉。
- `X`、`-`、`*`、核酸字母或其他符号不会被擅自删除，而会被报告为错误。
- 编号转成安全文件名后仍必须唯一。
- 如果编号完全由中文或其他不适合作为文件名的字符组成，请先增加一个
  唯一的英文/数字编号列，例如 `VHH-001`。

## 2. 打开远程终端

```bash
cd /vepfs-mlp2/queue010/20262203012/PULSE_project/DrugDesign-agent-vhh
export PYTHONPATH="$PWD/src"
```

后面的命令都在这个目录执行。

## 3. 转换 XLSX

假设：

- 文件名是 `candidates.xlsx`
- 工作表名是 `精简原始数据`
- 编号列是 `抗体名称/编号`
- 序列列是 `重链/VHH序列`

执行：

```bash
python3 -m drug_agent_vhh prepare-fasta \
  --input candidates.xlsx \
  --output candidates.fasta \
  --id-column "抗体名称/编号" \
  --sequence-column "重链/VHH序列" \
  --sheet "精简原始数据"
```

列名和工作表名必须与Excel中显示的文字一致。若表头不在第1行，例如在
第3行，再增加：

```bash
--header-row 3
```

如果不写 `--sheet`，程序会使用XLSX中的第一个工作表；为避免选错，
多工作表文件建议总是明确填写。

## 4. 转换 CSV

```bash
python3 -m drug_agent_vhh prepare-fasta \
  --input candidates.csv \
  --output candidates.fasta \
  --id-column "抗体名称/编号" \
  --sequence-column "重链/VHH序列"
```

CSV默认按 `UTF-8/UTF-8 with BOM` 读取，并自动识别逗号、分号、Tab或
竖线分隔符。

如果CSV使用其他编码，例如GB18030：

```bash
--csv-encoding gb18030
```

如果需要手动指定分隔符，例如分号：

```bash
--delimiter ";"
```

CSV没有工作表，因此不要填写 `--sheet`。

## 5. 正常完成后会得到什么

程序会生成两个文件：

```text
candidates.fasta
candidates.fasta.manifest.json
```

- `candidates.fasta`：真正送入评价工作流的候选序列。
- `candidates.fasta.manifest.json`：记录原始文件路径和SHA256、实际
  工作表、列名、源行号、候选编号、序列长度和输出文件SHA256。

manifest不重复保存完整序列，只保存序列SHA256。

终端还会显示：

- `records_written`：成功写入多少条序列。
- `blank_rows_ignored`：忽略了多少个完全空白行。
- `invalid_rows_skipped`：显式跳过了多少个问题行。

## 6. 遇到错误怎么办

默认采用严格模式：只要发现一个问题行，就不会生成FASTA。终端会指出
具体Excel/CSV行号和原因。建议回到原始表格的副本中核对，再重新运行。

如果你已经检查过问题，并明确决定跳过错误行，可以增加：

```bash
--skip-invalid
```

被跳过的行和原因会写入manifest。不要只为了让命令成功而习惯性使用
这个参数。

为避免覆盖旧结果，输出文件已经存在时程序默认停止。确认确实要替换后
才使用：

```bash
--force
```

## 7. 转换后运行 Agent

先确认FASTA可以被读取：

```bash
head -20 candidates.fasta
```

然后运行完整评价：

```bash
python3 -m drug_agent_vhh evaluate \
  --input candidates.fasta \
  --config config/default.json \
  --output runs
```

NetMHCIIpan默认不会把这些候选上传到DTU网页，因此该维度会显示
`SKIPPED: external_sequence_upload_not_authorized`，后续模型仍会运行。
未经课题组明确批准，不要修改这个外部上传安全开关。

## 8. 当前功能边界

- 支持 `.xlsx` 和 `.csv`，不支持旧式 `.xls`。
- XLSX读取单元格保存值；如果序列来自公式但文件没有保存公式计算结果，
  该单元格可能被视为空值。
- 该步骤只做格式和氨基酸字符检查，不判断序列是否结合或阻断PVRIG；
  生物性质评价由后续模型完成。
