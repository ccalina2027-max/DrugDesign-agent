# PVRIG 结合／阻断优先漏斗变更记录（2026-08-02）

## 任务范围

用户确认当前项目不关注表达量，首要目标是获得值得实验验证的、靶向PVRIG并
可能阻断PVRIG–PVRL2的单体VHH。修改只涉及
`DrugDesign-agent-vhh`目录中的配置、控制代码、测试和说明文档。

## 修改前保护

由于项目目录不是Git仓库，先建立精确存档：

- `archives/pre_pvrig_binding_funnel_20260802T000000Z.tar.gz`
- SHA256：
  `10b236ff2b09d1df59c045073b1e2a2587be5e148cb05df85ffa8d3e325090bd`
- 内容：`src`、`config`、`tests`、`docs`、README、pyproject和AGENTS。

原因：允许比较和恢复旧代码／配置，同时不覆盖历史模型运行结果。

## 设计决策

1. RP3Net退出活动顺序和选择目标，但保留适配器。
   原因：当前主要终点不是表达。
2. ESM-C表达迁移头退出；当前配置不加载任何自定义任务头。
   原因：334条测试中表达迁移头全部给出不利结果，而且终点不是单体VHH表达。
3. ESM-C只保留通用VHH合理性和经验OOD证据。
   原因：这是其底座直接支持的通用表征用途，不能代替PVRIG靶向模型。
4. Boltz-2增加结构阻断代理。
   原因：复用已经生成的VHH–PVRIG结构，避免重复运行大型模型。
5. AbNatiV2降到第三目标层。
   原因：天然性可以辅助工程选择，但不应覆盖靶向性和阻断证据。
6. 所有目标采用分层Pareto，不使用加权总分。
   原因：不同性质的单位和生物学终点不可直接相加。

## 阻断代理实现

新增 `src/drug_agent_vhh/runners/blocking_proxy.py`。

确定性步骤：

1. 解析Boltz预测mmCIF；
2. 提取PVRIG–VHH 4.5 Å重原子接触；
3. 用PVRIG共同Cα对齐9E6Y参考结构；
4. 将9E6Y PVRL2变换到预测坐标；
5. 计算严格PVRIG–PVRL2界面覆盖；
6. 计算VHH／PVRL2空间占位重叠和原子近接触；
7. 输出数值、残基列表、RMSD、阈值和代理状态。

严格界面只纳入接口表中具有
`pvrl2_uniprot_contacts_within_4p5A`的残基。工程热点但不在9E6Y严格
4.5 Å接触列表中的位置不进入覆盖率分母。

阈值均标记为 `provisional_uncalibrated`。当前输出不能代替竞争实验。

## 选择逻辑

`src/drug_agent_vhh/selection.py`新增向后兼容的
`selection.objective_tiers`：

- 第一层：Boltz iPTM、界面覆盖、PVRL2空间竞争、NanoBind范围；
- 第二层：TNP和NetMHCIIpan风险；
- 第三层：AbNatiV2 VH2／VHH2天然性；
- 最后执行序列多样性。

第一层配置 `minimum_active_objectives=4`。模型范围内少于4个一级目标时，
选择停止并写入 `unmet_required_tiers`，避免错误地按低优先级指标选候选。

`selection.csv`增加完整等级向量和各目标层等级。

## 配置

新增并启用：

- `config/pvrig_binding_v1.json`
- `config/default.json`与上述命名配置一致
- pipeline：
  `0.4.0-pvrig-binding-first`

当前工具顺序：

`sequence_qc → anarcii → esmc_sequence_risk → tnp → abnativ2 →
netmhciipan43 → boltz2 → nanobind`

## 测试和发现的问题

新增：

- `tests/test_blocking_proxy.py`：人工几何样例验证界面映射、刚体对齐、
  覆盖率和PVRL2空间重叠。
- `tests/test_selection.py`：验证高优先靶向层不能被低优先风险层反转；
  验证缺少必需靶向证据时停止选择。

实施中发现并修正：

1. 第一次新增文件补丁的手工行数不足，远程文件被截断并产生SyntaxError。
   修正：以后由`difflib`自动生成补丁行数，重建完整文件；人工几何测试通过。
2. 中文文档经Windows代码页管道传输后变成问号。
   修正：中文文档改用SCP按原始UTF-8字节传输，并核对本地／远程SHA256。
3. README上下文补丁失败，产生`README.md.rej`。
   README本体未被失败补丁修改，随后以已校验UTF-8原稿更新。
   本次产生的`.orig/.rej`诊断文件未被删除，已统一移入
   `archives/patch_artifacts_20260802/`，可随时恢复查看。

## 最终防误选修正与端到端验证

全量回归测试共57项，全部通过；doctor显示序列质控加7个活动模型均
ready，RP3Net不在活动顺序中。

真实样例运行20260802T090727Z-181d8f71完成。PVRIG-A11产生完整结果，
但Boltz-2触发low_interface_iptm和
blocking_proxy_insufficient_structural_confidence，因此正式入选数为0，
候选被保留在selection.json的review_only列表。这修正了此前单候选即使关键
结构证据不足仍会得到Pareto第一名的问题。该结果只验证工作流路由正确，
不能证明模型预测准确，也不能证明该序列不结合。

## 尚未验证的科学问题

- 缺少已知不结合VHH，binder特异性未知；
- 阻断代理与竞争实验的相关性未知；
- 代理阈值、top-k召回和误杀率待真实标签校准；
- 单次Boltz构象的稳定性待多种子／多样本测试；
- 当前不能声称任何候选已经实验确认结合或阻断。
