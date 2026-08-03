# Model status and sources

状态日期：2026-07-30。这里的“已接入”指控制层已有统一适配器；
“可运行”必须同时满足环境、代码、权重、许可和冒烟测试。

## ANARCII

- 任务：VHH 编号、链型识别、IMGT CDR1/2/3 提取。
- 状态：2.0.6 已安装并用公开 VHH 实测。
- 优点：不依赖旧 HMM 编号流程，直接支持 VHH；结果是后续按 CDR/FR
  解释风险的共同坐标。
- 限制：编号分数只代表编号可信度，不代表结合或可开发性。
- 源码：https://github.com/oxpig/ANARCII
- 包：https://pypi.org/project/anarcii/2.0.6/
- 文献：https://doi.org/10.1093/bioadv/vbae202

## Boltz-2

- 任务：预测 VHH–PVRIG 复合物，并读取复合物结构可信度。
- 状态：2.2.1 包、结构/置信度权重和 `mols.tar` 已安装；文件在本地和
  远程均通过官方 SHA256 核验，并完成真实 GPU 端到端测试。
- 输入：PVRIG Q6DKI7 41–172 胞外构建体；VHH；两条链均使用空 MSA，
  不调用第三方 MSA 服务。
- 解释边界：Boltz-2 的 affinity head 面向小分子配体；本项目不会用它
  给 VHH–蛋白输出 Kd，只使用复合物可信度。
- 分数选择：同时报告整体 `confidence_score` 和界面 `iPTM`；Pareto
  使用更贴近两链界面的 `iPTM`，两者各有独立初始告警阈值。
- 示例结果：最终运行 `20260730T121631Z-5586fbe0` 的整体
  `confidence_score=0.6806`、`iPTM=0.4856`；由于 iPTM 低于初始
  0.5 告警线，状态为 `WARNING`，不作硬淘汰。
- 依赖范围：当前任务不会加载小分子 affinity checkpoint。项目 runner
  只替换官方命令中“无条件下载全部权重”的步骤；预处理、模型类和推理
  仍来自 Boltz 2.2.1。
- 传输说明：官方 Hugging Face 链路持续重置，改用 `hf-mirror.com`
  传输；精确字节数及 SHA256 与官方 LFS 指针完全一致后才启用。
- 源码：https://github.com/jwohlwend/boltz
- 包：https://pypi.org/project/boltz/2.2.1/
- 文献：https://doi.org/10.1101/2025.06.14.659707
- 权重：https://huggingface.co/boltz-community/boltz-2/tree/main

## NanoBind

- 任务：NanoBind-affi 亲和力范围预测。
- 状态：固定官方提交、隔离环境、随仓库发布的 NanoBind-affi 权重均已
  接入，并用公开 VHH/PVRIG 胞外构建体真实 GPU 实测。
- 示例结果：运行 `20260730T120414Z-c647c309` 输出
  `[3.5e-09,4e-09] M`；工作流保留 3.5–4.0 nM 区间，不把区间中点
  伪装成绝对 Kd。
- 解释边界：NanoBind 是计算预测；当前缺少不结合 VHH，尚不能把其区间
  当作 PVRIG binder 特异性或阻断证据。
- 源码：https://github.com/zhaosq17/NanoBind
- 文献：https://pmc.ncbi.nlm.nih.gov/articles/PMC13287458/
- 许可风险：仓库未检测到明确许可证，使用和再分发条件未知；当前仅限
  内部非商业科研验证，公开代码、权重或商业使用前需联系作者确认。

## RP3Net

- 任务：E. coli 小规模可溶性重组表达成功概率。
- 状态：0.0.2 包和 EBI 官方 checkpoint 已安装、校验并完成真实 GPU
  预测。
- 示例结果：运行 `20260730T120414Z-c647c309` 的表达成功概率为
  0.8287。
- 优点：终点比通用溶解度分数更接近实验“能否生产”。
- 限制：不是所有表达宿主的通用产量模型；阈值 0.5 仅是初始配置，
  尚未针对 VHH 校准。
- 包：https://pypi.org/project/RP3Net/0.0.2/
- 源码：https://github.com/RP3Net/RP3Net
- 权重：https://ftp.ebi.ac.uk/pub/software/RP3Net/v0.1/checkpoints/
- 文献：https://doi.org/10.1101/2025.05.13.652824

## Therapeutic Nanobody Profiler

- 任务：专门针对 nanobody 的可开发性指标和临床阶段范围提示。
- 状态：固定官方提交、ANARCI/HMMER、DSSP、NanoBodyBuilder2、
  PDBFixer/OpenMM 和 4 个 Zenodo 官方 nanobody 权重均已安装并校验；
  已完成真实结构建模和输出解析。
- 示例结果：运行 `20260730T120414Z-c647c309` 的 PNC 为红色，其余
  5 项为绿色，`developability_risk_count=1`，状态为 `WARNING`。
- 重复性边界：两次成功结构建模的连续表面指标略有变化，但观察到的
  交通灯分类均为 PNC 红色、其余绿色。因此第一版 Pareto 使用风险标志
  计数，不直接把连续表面指标当硬淘汰线；后续可增加多次建模与聚合。
- 优点：相较直接套用抗体 TAP，更符合 VHH 结构特点。
- 限制：临床阶段校准集只有 36 条；108 条实验数据也不足以代表所有
  VHH。风险线不能直接当作绝对淘汰标准。
- 源码：https://github.com/oxpig/TNP
- 文献：https://doi.org/10.1101/2025.08.11.669635

## AbNatiV2

- 任务：用 VH2 nativeness 作为人源性代理，同时用 VHH2 监测 VHH
  特征是否被破坏。
- 状态：2.0.8、VH2/VHH2 官方权重、ANARCI/HMMER 对齐依赖均已安装
  并真实运行；runner 显式读取整条序列的 `AbNatiV VH2 Score` 和
  `AbNatiV VHH2 Score`，不会误读 FR/CDR 子分数。
- 示例结果：运行 `20260730T120414Z-c647c309` 的 VH2 nativeness
  为 0.5372，VHH2 nativeness 为 0.8009。
- 许可：CC BY-NC-SA 4.0，只能用于非商业范围；项目外发或转商业前
  必须复核。
- 包：https://pypi.org/project/abnativ/2.0.8/
- 源码：https://gitlab.doc.ic.ac.uk/sormanni-lab/abnativ
- 文献 1：https://doi.org/10.1038/s42256-023-00778-3
- 文献 2：https://doi.org/10.1101/2025.10.31.685806

## NetMHCIIpan-4.3

- 任务：扫描 VHH 15-mer 的 HLA-II 呈递风险。
- 接入方式：第一版使用 DTU 官方网页服务；runner 以真实 FASTA 文件
  提交、轮询任务、保存原始 HTML/文本及 Job ID，并解析 `%Rank_EL`
  和强/弱结合标记。单次最多 15 个 HLA，26 面板会自动拆成 15+11。
- 面板：暂用 Paul 等人提出、IEDB TepiTool 使用的 26 个常见全球
  HLA-II 参考组合，包括 15 个 DR、6 个 DQ、5 个 DP。配置状态写为
  `provisional_global_reference_panel`，后续仍可按目标人群替换。
- 公开验证：DTU 官方样例 Q5QFB9 的快速验证任务
  `6A6B5DBE001EB151D1214D71` 成功，得到 88 个肽段–等位基因组合；
  完整面板任务 `6A6B5DE6001EB1E0D974A569` 和
  `6A6B5E0E001EB276ECA955C8` 成功，得到 2,288=88×26 个组合，
  15 个强结合和 66 个弱结合预测。原始响应与解析结果保存在
  `data/interim/model_outputs/netmhc-web-public-validation-20260730T142125Z/`。
- 安全边界：默认 `allow_external_sequence_upload=false`，候选白名单
  为空。普通工作流只返回
  `SKIPPED: external_sequence_upload_not_authorized`，不会上传任何
  项目/专利序列。即使有人只打开上传开关，空白名单也不会放行任何
  候选；必须精确命中非空白名单。公开验证脚本只在内存中放行固定的
  DTU 官方样例。严格安全门修正后的真网回归任务
  `6A6B61D7001EBF719705D938` 再次通过。
- 稳定性边界：网页表单不是公开 REST API；runner 已对暂时性 DNS/
  HTTP 故障重试，并保留服务端原始输出，但网页改版仍可能需要更新。
  如需批量处理敏感序列，申请本地学术包仍是更稳妥方案。
- 解释边界：结果是 HLA-II 呈递风险，不是临床免疫原性结论；全球参考
  面板也不等同于针对具体受试人群完成覆盖率优化。
- 服务：https://services.healthtech.dtu.dk/services/NetMHCIIpan-4.3/
- 学术包：https://services.healthtech.dtu.dk/software.php
- 模型文献：https://doi.org/10.1126/sciadv.adj6367
- 全球参考面板文献：https://doi.org/10.1016/j.jim.2015.03.022

## 阻断模块

- 目标：判断 VHH 是否占据或扰动 PVRIG–PVRL2 结合界面。
- 当前状态：缺失，专项调研后再定。
- 已有基础：9E6Y 和 8X6B 结构、9E6Y 界面残基表、PVRIG–PVRL2
  亲和力表。
- 待比较方案：界面空间重叠、竞争性复合物建模、几何/能量打分，以及
  用阳性阻断序列做回顾验证。
