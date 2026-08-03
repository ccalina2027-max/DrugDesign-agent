# Process log

## 2026-07-29：项目骨架

### 做了什么

- 在远程`PULSE_project`下建立独立`DrugDesign-agent-vhh`目录。
- 使用`src`布局，分离配置、数据、工具、编排、追踪、报告和测试。
- 定义统一的候选、上下文和工具结果数据结构。
- 实现FASTA读取和首个`sequence_qc`工具。
- 实现确定性工作流、运行清单、JSON/CSV报告和命令行入口。
- 添加无第三方依赖的单元测试。

### 为什么这样做

- 先建立稳定接口，后续不同评估模型才能被安全串联。
- 先用标准库完成闭环，确认系统结构不依赖大型模型环境。
- 每次运行保存manifest和单候选结果，确保失败可以复现。
- 第一个工具选择序列质控，因为所有后续模型都依赖合法VHH序列。

### 当前能做什么

- 读取多序列FASTA。
- 检查非法氨基酸、长度、半胱氨酸和潜在N糖基化基序。
- 输出候选状态、风险标记、JSON和CSV报告。

### 当前不能做什么

- 预测真实可表达性。
- 预测PVRIG亲和力或绝对KD。
- 判断是否真实阻断PVRIG–PVRL2。
- 给出临床免疫原性结论。

这些能力将在具体模型接入并验证后逐项开放。

## 2026-07-29：两轮复核与修正

### 第一轮

- 发现CSV报告代码错误地读取`ToolResult.name`，实际字段是
  `ToolResult.tool_name`。
- 原因：数据模型与报告模块字段名不一致，会在写报告时抛出
  `AttributeError`。
- 修正：统一使用`tool_name`，并重新执行单元测试和CLI冒烟测试。

### 第二轮

- 修正全部工具均为`SKIPPED`时被错误汇总为`PASS`的问题。
- 拒绝注册重名工具，避免结果列和模型来源无法区分。
- 将FASTA原始ID转换为稳定、文件名安全的候选ID，同时在元数据中
  保留原始ID；若转换后发生重名则明确报错。
- 增加配置结构、必填项目字段和序列质控阈值验证，使错误在模型运行前
  暴露。
- 将自定义配置文件路径和SHA256写入运行清单；使用默认配置时记录
  `built_in_defaults`。
- 为上述边界情况增加回归测试，防止后续接入模型时再次出现。

### 复核原则

- `PASS`只表示已执行工具的规则通过，不代表真实亲和力、阻断活性、
  可表达性或临床安全性。
- `SKIPPED`保持为未评估，不把“没有结果”误写成“通过”。
- 候选ID既要能追溯原始专利/实验编号，也不能被用来写出运行目录。
- 配置和输入均记录哈希，保证同一版本能够核对来源。

### 验证证据

- `python3 -m unittest discover -s tests -v`：10项测试全部通过。
- `python3 -m compileall -q src tests`：通过。
- `python3 -m drug_agent_vhh doctor`：确认Python 3.11.4和包版本0.1.0。
- 自定义配置CLI冒烟运行：
  `20260729T051133Z-6daa6754`，生成manifest、候选JSON和JSON/CSV摘要。
- 运行清单中的`config/default.json`哈希与`sha256sum`结果一致。
- 内置默认配置CLI冒烟运行：
  `20260729T051513Z-0dabbe58`，运行清单中的配置来源正确记录为
  `built_in_defaults`。
- 旧项目名、`TODO/FIXME/XXX`和超过100字符的Python行均未检出。
- 远程机未安装`ruff`、`mypy`和`rg`；本次未擅自安装依赖，
  以单元测试、`compileall`和基础文本检查替代。

## 2026-07-30：七模型第一版接口与多目标选择

### 1. 明确设计边界

- 将“可替换、可调参”写入配置和模型注册表。
- 第一版仍固定单体 VHH/PVRIG；阻断模块标为
  `deferred_pending_research`。
- 控制层不预测性质，每个模型通过统一 JSON 请求/响应协议接入。
- 明确不使用加权总分，采用 Pareto 分层和序列编辑距离多样性选择。

原因：先稳定接口、数据语义和失败状态，后续替换模型时不需要重写
工作流，也能避免不同量纲被一个任意总分掩盖。

### 2. 建立隔离模型运行目录

模型环境、仓库、权重、缓存和日志建立在项目外：

```text
/vepfs-mlp2/queue010/20262203012/PULSE_model_runtime/DrugDesign-agent-vhh
```

原因：根分区缓存空间不足，且 GB 级权重不应混入项目源码。没有使用
sudo，也没有改系统 Python。

### 3. 接入统一适配器和 runner

- 增加 `ConfiguredModelTool`、模型注册表和每模型独立 runner。
- 请求中保存候选、上下文、版本、参数、阈值和路径。
- 响应统一转换为 `ToolResult`；超时、非零退出和无响应均显式记录。
- `doctor` 检查模型声明状态、Python、runner、必需路径、权重最小大小
  和可用的官方 SHA256。

原因：不同模型的安装方法和输出完全不同，需要在模型环境边界完成
翻译，而不是让主工作流依赖每个模型的内部实现。

### 4. 逐模型安装和验证

- ANARCII 2.0.6：在独立环境安装；用公开 VHH 完成实际编号测试，
  得到重链编号和 IMGT CDR。
- Boltz-2 2.2.1：包和命令参数检查通过。首次冒烟测试发现 runner
  错误解析虚拟环境符号链接，已修正 Boltz/TNP/AbNatiV2 三个同类
  runner。再次测试时远程机连接 Hugging Face 长期处于 `SYN-SENT`，
  权重未开始下载，暂停。
- RP3Net：先发现默认镜像只有 0.0.1，随后从官方 PyPI 更新到 0.0.2；
  修正 PyTorch 2.5.1 与基础 `torchvision` 不兼容的问题，实际导入
  通过。官方 EBI 约 2.4 GB 权重传输过慢，不完整文件改名为
  `.partial` 后暂停。
- TNP：确认正确项目为 `oxpig/TNP`，而非 PyPI 上同名 GCP 包。官方
  源码传输卡住；同时依赖 Python 3.10、旧 ANARCI、
  NanoBodyBuilder2 和 DSSP，暂停。
- AbNatiV2 2.0.8：CLI 安装并修正 Matplotlib 版本兼容问题；官方
  Zenodo 权重传输过慢，且自动对齐仍缺旧 ANARCI，暂停。不完整权重
  改名为 `.partial`。
- NetMHCIIpan-4.3k：确认 DTU 当前学术包需要人工申请，没有绕过许可；
  HLA-II 等位基因面板仍待确认。
- NanoBind：确认正确官方仓库和文献；仓库未检测到明确许可且源码/
  权重/入口尚未核验，因此没有执行未知代码，暂停。

原因：用户要求“有问题先暂停并继续”，因此没有让任何单模型下载阻塞
控制层和其他模块。

### 5. 修正 PVRIG 模型输入

原始 UniProt FASTA 是 326 aa 全长跨膜蛋白。根据数据包
`structure_index.csv` 中 9E6Y 链 A 映射，建立 Q6DKI7 41–172 的
132 aa 胞外构建体，保存到 `data/processed/targets`，并记录原始和
新序列 SHA256。

原因：把信号肽、跨膜段和胞内尾一起送入可溶性 VHH–PVRIG 复合物预测
会造成不合理输入。原始 FASTA 保持不变。

### 6. Pareto 和序列多样性

- 实现精确非支配前沿排名，不生成 `weighted_total_score`。
- 在每一前沿内用归一化 Levenshtein 距离贪心选择多样序列。
- `FAIL/ERROR` 作为硬排除。
- 若一个活动维度仅个别候选缺分，排除这些候选并记录原因，不会把该
  维度对所有候选静默关闭。

### 7. 验证证据

- `python3 -m json.tool config/default.json`：通过。
- `python3 -m compileall -q src tests`：通过。
- `python3 -m unittest discover -s tests -v`：13 项全部通过。
- RP3Net 实际导入：RP3Net 0.0.2、PyTorch 2.5.1+cu124、
  torchvision 0.20.1+cu124、peft 0.17.1。
- `doctor`：包版本 0.2.0；序列质检和 ANARCII 为 `ready`，其余模型
  均给出可追溯暂停原因。

### 8. 仍未验证

- Boltz-2 权重和一次完整 GPU 推理。
- RP3Net、TNP、AbNatiV2、NetMHCIIpan 和 NanoBind 的真实模型输出。
- 七模型输出阈值的 PVRIG/VHH 任务校准。
- PVRIG–PVRL2 阻断判定和湿实验命中率。

没有这些证据前，不将对应模块称为可用，也不把 `SKIPPED` 当成通过。

### 9. 最终端到端复核和修正

- 公开示例首次端到端运行：
  `20260730T082949Z-19b61e2f`。控制层、报告和跳过机制正常。
- 读取候选 JSON 时发现 ANARCII 的编号数组含 IMGT 对齐缺口 `-`，
  初版错误地把缺口写进 CDR 序列并计入长度。
- 修正为 CDR 和编号证据仅保留真实残基；第二次运行
  `20260730T083302Z-a9767024` 验证 CDR 无缺口。
- 第二次复核发现 `numbered_residue_count` 仍引用未过滤数组，修正为
  真实编号列表长度。
- 最终运行 `20260730T083404Z-4d4f0647`：示例序列和编号残基数均为
  127；CDR1、CDR2、CDR3 分别为 8、8、20 aa；ANARCII 状态为
  `PASS`，未就绪模型均为 `SKIPPED`，加权总分明确为 `false`。
- 最终再次执行 `compileall` 和 13 项单元测试，全部通过。
- 项目中未发现 `.orig` 或 `.rej`，也没有遗留 Boltz、wget 或 Git
  下载进程。

这些旧运行目录有意保留，用于展示发现错误、修正和再验证的审计链。

## 2026-07-30：真实模型补齐、问题修复与再次验证

### 1. 下载与环境策略

- 发现远程根分区已满；没有继续向 `/root` 写缓存，而是把 Conda、pip、
  Torch、临时文件和模型缓存统一指向项目外的
  `/vepfs-mlp2/queue010/20262203012/PULSE_model_runtime/DrugDesign-agent-vhh`。
- classic Conda solver 长时间无进展，终止本任务对应进程后改用 libmamba；
  没有终止其他用户进程。
- 对远程机很慢或持续重置的官方文件，采用“本地临时目录断点续传 →
  官方校验和核验 → SCP → 远程再次核验”的流程。

原因：模型文件达到 GB 级，下载成功不等于文件完整；两端哈希一致才能
同时排除下载和传输损坏。

### 2. RP3Net

- 安装 RP3Net 0.0.2 和匹配的 PyTorch/CUDA 环境。
- 从 EBI 官方目录取得 `rp3net_v0.1_d.ckpt`，远程 SHA256 为
  `443743bd031689aaf17dc6f7c22c5da3d23cf87b38e10341f114b27d651e6d2b`。
- 修正 runner 的设备路由和 checkpoint 证据；运行
  `20260730T092945Z-e977af5a` 得到公开 VHH 的 E. coli 表达成功概率
  0.8287。

### 3. NanoBind

- 固定官方提交 `6cd50221ce38d7a2aabf076dafe0584ae3dcf7f7`，建立隔离环境并
  核验随仓库发布的 NanoBind-affi 权重。
- runner 按官方 `predict_affi.py --nb --ag --output` 入口执行；支持有界、
  左截断、右截断和多区间输出。
- 运行 `20260730T095027Z-5dbf9c52` 输出 `[3.5e-09,4e-09] M`。
  报告保留区间，不构造点 Kd。
- 仓库没有检测到许可证。代码当前仅用于内部非商业科研验证，公开、
  再分发或商业使用条件仍待作者确认。

### 4. AbNatiV2

- 从官方 Zenodo 记录取得 VH2/VHH2 权重并核验，补齐 ANARCI/HMMER
  对齐依赖。
- 发现旧 runner 会从包含模型名的多个数字列中选最后一列，可能把 FR
  子分数误当整条序列分数；修正为严格读取 `AbNatiV VH2 Score` 和
  `AbNatiV VHH2 Score`。
- 运行 `20260730T095027Z-5dbf9c52` 得到 VH2 0.5372、VHH2 0.8009，
  并保留所有原始分区分数作为证据。
- 许可为 CC BY-NC-SA 4.0，当前只适用于非商业科研。

### 5. Therapeutic Nanobody Profiler

- 固定官方提交 `29dcac72f1380e8538e8870f45a699d3c6156162`，安装
  ANARCI/HMMER、DSSP、NanoBodyBuilder2，并取得 Zenodo 记录
  `7258553` 的 4 个 nanobody 权重。
- 四个文件的 MD5 与 Zenodo 公布值一致；本地与远程 SHA256 再次一致。
- 首次真实运行 `20260730T120000Z-f79a2959` 暴露官方依赖清单遗漏：
  ImmuneBuilder 导入精修模块时缺少 PDBFixer，工作流正确记录为
  `ERROR` 并硬排除候选。
- 从 conda-forge 在 TNP 隔离环境补装 PDBFixer 1.11/OpenMM 后，运行
  `20260730T120414Z-c647c309` 成功。公开 VHH 的 PNC 为红色，其余
  5 项为绿色；报告为 `WARNING`，不是实验失败。
- 两次成功运行的连续表面指标略有差异，但风险颜色相同；第一版 Pareto
  因此使用红/黄风险计数，不直接使用这些连续值做硬淘汰。

### 6. Boltz-2

- 远程和本地到 Hugging Face 官方文件端点均持续重置；浏览器下载也会
  中断。改用 `hf-mirror.com` 作为公开文件运输通道。
- `boltz2_conf.ckpt` 精确字节数为 2,286,561,469，SHA256 为
  `090e82ac8c92f5e943fa1b39e7410a44027bea7243c0bbb3caa67a77fc1428e1`。
- `mols.tar` 精确字节数为 1,855,662,080，SHA256 为
  `39e076d96dbec6b4e86982bbda16f3a53a2a60c9bdc17828d88f6f9a0c7d1fd7`。
- 两者均与 Boltz 官方 Hugging Face LFS 指针一致，并在 SCP 后于远程
  再次核验。
- 官方命令会无条件下载小分子 affinity checkpoint，但当前 YAML 没有
  请求 affinity 属性。runner 只替换该下载函数，结构预处理、Boltz-2
  模型类和推理保持官方 2.2.1；未使用的 affinity checkpoint 不再列为
  前置条件。
- 首次完整运行 `20260730T120819Z-8e6c11d4` 得到整体
  `confidence_score=0.6806`、`iPTM=0.4856`。复核后认为整体分数可能
  掩盖较低的界面可信度，因此 Pareto 维度改为 `iPTM`，并增加独立
  `interface_iptm_warning=0.5`；低 iPTM 只触发复核告警，不作硬淘汰。

### 7. 当前真实边界

- NetMHCIIpan-4.3k 仍需课题组按 DTU 要求申请学术包；没有绕过授权。
- HLA-II 等位基因面板仍为空，需要按目标人群确定。
- PVRIG–PVRL2 阻断模块仍未建立，当前结果不能解释成“已阻断”。
- 当前阈值尚未用 PVRIG/VHH 湿实验标签校准；模型分数是第一版基线，
  不是最终淘汰线。

### 8. iPTM 修正后的最终验证

- 最终端到端运行：`20260730T121631Z-5586fbe0`。
- 真实状态：sequence_qc、ANARCII、RP3Net、NanoBind 为 `PASS`；
  TNP、AbNatiV2、Boltz-2 为带明确原因的 `WARNING`；
  NetMHCIIpan 为 `SKIPPED`。
- Boltz-2 的 `low_interface_iptm`、TNP 的 `tnp_red:PNC` 和
  AbNatiV2 的 `low_vh2_nativeness` 均保留为待复核信息，没有把候选
  直接硬淘汰。
- Pareto 活动维度为 `boltz2.iptm`、NanoBind 亲和力上界、RP3Net
  表达概率、TNP 风险计数和 AbNatiV2 VH2 nativeness；NetMHCIIpan
  因无分数明确标为 inactive。
- `weighted_total_score_used=false`；候选经 Pareto 与多样性流程选中。
- `python3 -m compileall -q src tests`：通过。
- `python3 -m unittest discover -s tests -v`：20 项全部通过。
- 当时最终 `doctor`：7 个模块（含 sequence_qc）为 ready；当时唯一
  未就绪项为 NetMHCIIpan-4.3k，命令因此按设计返回非零退出码。

## 2026-07-30：NetMHCIIpan-4.3 网页后端接入

### 1. 为什么采用网页后端

- DTU 本地学术包需要课题组人工申请，第一版无法立即部署。
- 用户明确允许先接入网页做验证，因此仅对 DTU 官方公开样例进行真实
  提交；项目专利序列仍按敏感研究数据处理，没有上传。
- 官方服务页限制每次最多 5,000 条序列、15 个 HLA。网页未提供公开
  REST API，因此实现保留表单端点、Job ID、原始 HTML 和文本，避免
  只留下无法审计的最终分数。

### 2. 面板与安全设计

- 暂用 Paul 等人 2015 年提出、IEDB TepiTool 使用的 26 个常见全球
  HLA-II 组合：15 DR、6 DQ、5 DP；配置明确标为“临时全球参考面板”。
- 26 个组合按网页上限自动拆为 15+11 两批，最终再合并。
- 默认 `allow_external_sequence_upload=false`，并要求候选 ID 同时
  出现在精确白名单中。任一条件不满足即返回
  `SKIPPED: external_sequence_upload_not_authorized`。
- 公开验证脚本只在内存中放行固定 ID
  `Q5QFB9_DTU_PUBLIC_SAMPLE`，不会改写默认配置。

### 3. 接入中发现的问题与修正

1. 远程机第一次访问服务时出现暂时性 DNS 解析失败。runner 增加仅针对
   暂时性网络/HTTP 错误的指数退避重试，并限制最大尝试次数。
2. 第一版用文本框模拟粘贴序列，服务端实际返回
   `You must specify input file by using -f`，任务不会完成。改为与官方
   表单一致的 multipart FASTA 文件上传，并增加服务端错误快速识别。
3. 输出中无结合标记的普通行会省略最后一列，初版解析器因此漏掉这些行。
   修正为接受可选 `BindLevel`，同时保留 `%Rank_EL`。
4. 汇总文字 `Number of strong binders...` 曾被误识别为一条 rank=0
   记录。修正为首列必须是整数肽段位置，并增加回归测试。
5. 验证脚本错误分支的输出目录曾回退到 `config/`。修正后将该文件移动
   到独立审计运行目录，没有删除历史证据。
6. 最终代码复核发现：如果有人把上传开关改为真但保留空白名单，旧逻辑
   会放行全部候选。默认配置始终为假，所以此前没有上传项目序列；为
   消除未来误操作风险，现改为白名单必须非空且候选 ID 必须精确命中，
   并新增四种授权状态回归测试。

### 4. 真实验证证据

- 浏览器手工验证：任务 `6A6B52B1001E8CD62474DED8`，DTU 官方样例
  Q5QFB9、DRB1_0301，得到 88 行预测。
- 修正后的快速脚本验证：
  `netmhc-web-public-validation-20260730T142045Z`，任务
  `6A6B5DBE001EB151D1214D71`，88 个组合、0 强、0 弱、
  最小 `%Rank_EL=13.65`，耗时约 17.5 秒。
- 完整 26 面板验证：
  `netmhc-web-public-validation-20260730T142125Z`，任务
  `6A6B5DE6001EB1E0D974A569` 和
  `6A6B5E0E001EB276ECA955C8`，共 2,288=88×26 个组合、
  15 强、66 弱、最小 `%Rank_EL=0.03`，耗时约 64 秒。
- 严格白名单修正后的快速真网回归：
  `netmhc-web-public-validation-20260730T143814Z`，任务
  `6A6B61D7001EBF719705D938`，仍只提交 DTU 官方公开样例，88 个
  组合、0 强、0 弱、最小 `%Rank_EL=13.65`，耗时约 18 秒。
- `python3 -m compileall -q src tests`：通过。
- `python3 -m unittest discover -s tests -v`：29 项全部通过。
- 最终 `doctor`：8 个模块（含 sequence_qc）技术前置检查全部通过。

### 5. 当前解释边界

- 完整面板的 `WARNING` 来自公开 Q5QFB9 的预测强结合肽，只用于证明
  告警链路有效，不是 PVRIG VHH 的项目结论。
- 网页预测是 HLA-II 呈递风险，不等于临床免疫原性。
- 全球 26 面板是第一版参考方案，不代表所有地区或个体的覆盖率最优。
- 普通工作流保持外部上传关闭；是否上传项目候选必须由课题组另行批准。

### 6. 默认安全门下的完整漏斗复核

- 当前配置最终运行：`20260730T143008Z-3cd330b9`，候选
  `PVRIG-A11`。
- sequence_qc、ANARCII、RP3Net、NanoBind 为 `PASS`；TNP、
  AbNatiV2、Boltz-2 为带明确原因的 `WARNING`。
- NetMHCIIpan 响应为
  `SKIPPED: external_sequence_upload_not_authorized`；产物目录只有
  本地 request、response 和 FASTA，没有网页 submission 日志或 Job ID，
  证明默认配置没有外传候选。
- Pareto 活动维度为 iPTM、NanoBind 亲和力上界、RP3Net 表达概率、
  TNP 风险计数和 VH2 nativeness；NetMHCIIpan 强结合数因无项目分数
  明确记为 inactive。
- 候选被 Pareto/多样性流程选中，
  `weighted_total_score_used=false`。

### 7. 严格白名单修正后的最终完整复核

- 最终运行：`20260730T144104Z-1ef635f1`。
- 工具状态与科学告警均正常：4 个 `PASS`、TNP/AbNatiV2/Boltz-2
  3 个 `WARNING`、NetMHCIIpan 1 个安全性 `SKIPPED`。
- NetMHCIIpan 明确返回
  `external_sequence_upload_not_authorized`，没有产生 submission
  文件或网页 Job ID。
- Pareto 仍使用 5 个真实活动维度，候选被选中，
  `weighted_total_score_used=false`。
- 至此安全修正后的编译、29 项测试、公开样例真网验证、全部模型
  端到端运行均有独立证据。

### 8. 文档同步复核与修正

- 批量 `scp` 到 `docs/` 时曾保留本地中转文件名，导致正式
  `MODEL_STATUS.md`、`RUNBOOK.md`、`REVIEW.md` 一度仍是旧状态，
  并产生 `netmhc_web_*` 副本；代码、配置和模型运行不受影响。
- 修正为每份源文件分别指定唯一远程目标，重新同步根目录 README 和
  4 份正式 docs 文件。
- 用文件字节数及关键字段检索确认正式路径现已包含最终运行
  `20260730T144104Z-1ef635f1`、默认上传安全门和 29 项测试记录。
- 多余副本未擅自删除，按全局删除约定列入交付时的待确认删除表。
