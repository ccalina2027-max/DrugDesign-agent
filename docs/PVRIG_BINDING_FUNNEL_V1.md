# PVRIG 结合／阻断优先漏斗 V1

## 1. 目标和结论边界

第一版对象固定为单体 VHH，靶标为 human PVRIG，预期机制为阻断
PVRIG–PVRL2。工作流的任务是给候选序列排序并提供可追溯证据，不是直接
证明候选已经结合或阻断。

允许的结论：

- “PVRIG 结合结构证据较强／较弱”；
- “预测表位与已知 PVRIG–PVRL2 界面重叠”；
- “结构竞争代理支持／不支持／证据不足”；
- “建议优先进行 BLI、SPR 或竞争阻断实验”。

禁止的结论：

- 在没有实验标签时称候选为“已确认 binder”；
- 把 NanoBind 的范围预测写成单体 VHH 的绝对 KD；
- 把结构空间重叠写成“已经证明阻断”；
- 把 NetMHCIIpan 风险较低写成“无免疫原性”。

## 2. 当前默认漏斗

使用配置：`config/default.json`。同内容的命名版本保存在
`config/pvrig_binding_v1.json`。

| 顺序 | 模块 | 决策用途 |
|---|---|---|
| 1 | Sequence QC | 非标准氨基酸、长度、半胱氨酸等基础硬检查 |
| 2 | ANARCII | 确认 VHH 格式、编号和 CDR |
| 3 | ESM-C 600M | 通用序列合理性和自然 VHH 参考分布外风险 |
| 4 | TNP | 可开发性风险；不再与结合证据同级 |
| 5 | AbNatiV2 | VH/VHH 天然性；处于最低优先层 |
| 6 | NetMHCIIpan-4.3 | 面向暂定全球等位基因面板的 MHC-II 风险 |
| 7 | Boltz-2 | VHH–PVRIG 复合物可信度、表位和结构竞争代理 |
| 8 | NanoBind | PVRIG–VHH 亲和力范围代理 |
| 9 | 分层 Pareto + 多样性 | 先结合／阻断，再风险，最后天然性和序列多样性 |

RP3Net 和 ESM-C 表达迁移任务头不在当前运行顺序、选择目标或状态汇总中。
RP3Net 适配器仍然保留，必要时可由配置重新启用。

ESM-C 的自定义表达、来源域和热稳定性任务头均未进入当前默认配置。当前
ESM-C 只承担通用序列表征、VHH 合理性百分位和经验 OOD 风险，不承担
PVRIG 靶向性预测。

## 3. 阻断结构代理如何计算

参考结构使用 PDB 9E6Y：

- 9E6Y 是 PVRIG／PVRL2 X-ray 复合物，分辨率 2.20 Å；
- 9E6Y chain A 1–132 映射到 UniProt Q6DKI7 41–172；
- chain D 是 PVRL2 参考配体；
- 项目内严格界面表只纳入 9E6Y 中 4.5 Å 内具有 PVRL2 原子接触的
  PVRIG 残基。

公开来源：

- [RCSB PDB 9E6Y](https://www.rcsb.org/structure/9E6Y)
- [结构研究 PMID 40285356](https://pubmed.ncbi.nlm.nih.gov/40285356/)
- [Boltz-2 官方代码](https://github.com/jwohlwend/boltz)
- [ESM-C 官方代码](https://github.com/Biohub/esm)

每个候选的确定性步骤：

1. Boltz-2 预测 PVRIG chain A 与 VHH chain B 的复合物。
2. 读取预测 mmCIF，提取 PVRIG–VHH 4.5 Å 重原子接触残基。
3. 用共同的 PVRIG Cα 原子将 9E6Y PVRIG 刚体对齐到预测 PVRIG。
4. 将同一个变换应用到 9E6Y PVRL2，得到“如果天然配体仍结合”时的位置。
5. 计算 VHH 预测表位覆盖多少严格 PVRIG–PVRL2 界面残基。
6. 计算 VHH 与对齐后 PVRL2 的空间占位重叠和原子近接触。
7. 同时记录 PVRIG 对齐 RMSD、距离阈值、残基列表、结构文件和模型参数。

主要数值：

| 字段 | 含义 |
|---|---|
| `iptm` | Boltz-2 界面结构可信度代理 |
| `blocking_interface_coverage` | 被 VHH 预测表位覆盖的严格 PVRIG–PVRL2 界面比例 |
| `binding_epitope_interface_fraction` | VHH 预测表位中位于天然配体界面的比例 |
| `pvrl2_steric_overlap_vhh_residue_fraction` | 与对齐后 PVRL2 空间重叠的 VHH 残基比例 |
| `reference_target_alignment_ca_rmsd_angstrom` | 参考 PVRIG 和预测 PVRIG 对齐后的 Cα RMSD |

三态／四态说明：

- `INTERFACE_COMPETITION_SUPPORTED`：结构可信度、界面覆盖和配体空间
  重叠同时达到暂定阈值；
- `INTERFACE_COMPETITION_REVIEW`：出现部分重叠，但证据不完整；
- `INTERFACE_COMPETITION_NOT_SUPPORTED`：没有观察到界面或空间竞争证据；
- `INSUFFICIENT_STRUCTURAL_CONFIDENCE`：iPTM 过低或参考对齐不可靠；
- `ERROR`：结构、映射或计算失败；不得静默跳过。

当前 3 个界面残基、3 个 VHH／PVRL2 重叠残基等阈值均为
“provisional_uncalibrated”。它们只能用于路由和排序，不能作为已经验证的
生物学阈值。

## 4. 分层 Pareto 决策

工作流不使用总分，也不把不同单位压成一个数字。

第一层：PVRIG 结合和阻断

- Boltz-2 `iptm`：最大化；
- `blocking_interface_coverage`：最大化；
- `pvrl2_steric_overlap_vhh_residue_fraction`：最大化；
- NanoBind `affinity_upper_molar`：最小化。

第一层要求 4 个目标都在本批候选中成功产生。如果一级证据不足，工作流会
停止正式候选选择，而不是退化为只按人源性或可开发性排序。

第二层：风险

- TNP 可开发性风险计数：最小化；
- NetMHCIIpan 强结合肽计数：最小化。

第三层：较低优先级天然性

- AbNatiV2 VH2 和 VHH2 天然性：最大化。

算法先计算第一层 Pareto 前沿；只有第一层等级相同的候选才比较第二层，
再比较第三层。最后按序列编辑距离选择多样候选。因此，低优先级
AbNatiV2 不能把PVRIG结合／阻断证据更好的候选挤到后面。

### 4.1 正式候选、待复核和拒绝

为了避免“单候选自动成为Pareto第一名”，选择前先执行证据路由：

- selected：关键结构证据可信，进入正式分层Pareto和多样性选择；
- review_only：保留全部模型结果和结构，暂不进入正式候选集；
- rejected：硬检查为FAIL或工具为ERROR。

当前会触发review_only的主要证据包括：Boltz-2界面iPTM过低或缺失、
阻断代理证据不足／不支持／报错，以及ESM-C达到经验99%极端OOD风险。
这些规则只是保守路由，不等于候选已被证明不结合。规则位于
selection.review_only_flags，后续有真实标签后必须重新校准。

## 5. 如何运行

在远程项目终端执行：

```bash
cd /vepfs-mlp2/queue010/20262203012/PULSE_project/DrugDesign-agent-vhh
export PYTHONPATH="$PWD/src"

python3 -m drug_agent_vhh doctor --config config/default.json

python3 -m drug_agent_vhh evaluate \
  --input examples/example_vhh.fasta \
  --config config/default.json \
  --output runs
```

如果输入是 XLSX 或 CSV，先使用 `prepare-fasta` 转换。详细参数见
`docs/PREPARE_FASTA.md`。

每次运行重点查看：

- `manifest.json`：模型顺序、版本、输入哈希和运行环境；
- `summary.csv`：每个候选的模型状态和分数；
- `selection.json`：完整分层目标、等级向量和淘汰原因；
- `selection.csv`：候选、一级 Pareto 等级、完整优先级向量；
- `candidates/<candidate_id>.json`：单条序列的完整证据；
- Boltz-2 的预测 mmCIF：复核表位和空间重叠。

## 6. 回退

修改前存档：

`archives/pre_pvrig_binding_funnel_20260802T000000Z.tar.gz`

SHA256：

`10b236ff2b09d1df59c045073b1e2a2587be5e148cb05df85ffa8d3e325090bd`

回退时应先把存档解压到独立临时目录进行比较，不要直接覆盖当前项目。
确认差异后，只恢复需要的代码和配置文件。

## 7. 已知缺口和下一步验证

1. 缺少已知不结合 VHH，不能验证 binder／non-binder 特异性。
2. 当前阻断代理没有竞争实验标签，阈值和排序准确性均待验证。
3. 单次 Boltz-2 构象不能代表结构稳定性；后续应测试多种子／多样本一致性。
4. NanoBind 是代理范围预测，不能替代 BLI／SPR。
5. 可靠终点至少需要：
   - PVRIG 结合：BLI、SPR 或等价实验；
   - PVRIG–PVRL2 阻断：竞争 BLI、竞争 ELISA 或细胞功能实验；
   - 非特异性：至少加入相关免疫检查点／Ig 类蛋白对照。
6. 有标签后比较 top-k 命中率、优质候选召回率、误杀率、校准、稳定性和
   计算成本；无标签时不能依据模型一致性判断谁更准确。
