# PVRIG VHH 漏斗 V2：靶标模板、多次结构复核与 IMGT-CDR 多样性

日期：2026-08-02  
流水线版本：`0.5.0-pvrig-template-multiseed-cdr`

## 1. 目标与边界

本版本面向单体 VHH，靶标为 human PVRIG，目标机制为阻断 PVRIG–PVRL2。它用于对候选序列做计算筛选和排序，不等同于实验验证。

当前没有可靠的 PVRIG 不结合 VHH 阴性集，也没有同一实验平台上的完整亲和力、阻断和可开发性标签。因此：

- 结构结果是待实验校准的代理证据，不能写成“已证明阻断”；
- NanoBind 输出是亲和力范围代理，不能写成单体 VHH 的绝对实验 KD；
- NetMHCIIpan 只能描述潜在 MHC-II 呈递风险，不能写成“无免疫原性”；
- 最终优先级仍需用 SPR/BLI、细胞阻断实验和基础可开发性实验确认。

## 2. 本版为什么修改

早期版本把单次 Boltz-2 的 `iPTM < 0.50` 当成过严的分类边界。单次结构预测会受随机种子、MSA、采样和构象不确定性影响，iPTM 本身也不是实验亲和力或阻断率。因此本版改为：

1. 仅固定 PVRIG 的实验结构模板，减少每次重新预测靶标自身构象带来的变化；
2. 对每条候选进行 5 个随机种子的结构预测；
3. 保存连续 iPTM、界面位置、构象聚类和跨种子稳定性，不用单次 0.50 阈值直接淘汰；
4. 结构证据不足或不稳定时进入 `REVIEW`，而不是轻率地当作不结合；
5. 多样性按 IMGT 对齐后的 CDR1/2/3 绝对残基差异计算。

## 3. PVRIG 靶标模板

Boltz-2 输入包含两条链：

- chain A：PVRIG（UniProt Q6DKI7，41–172）；
- chain B：候选 VHH。

9E6Y 中的 PVRIG chain A 仅作为靶标模板，不把 PVRL2 链或任何已知配体模板提供给候选 VHH，也不为 VHH 提供结构模板。这样固定的是 PVRIG 已知构象，而不是预先指定 VHH 应该怎样结合。

项目内模板产物：

```text
data/processed/targets/PVRIG_9E6Y_chain_A_template.pdb
data/processed/targets/PVRIG_9E6Y_chain_A_template.pdb.manifest.json
```

模板由 `scripts/prepare_pvrig_chain_template.py` 生成，并保存来源和 SHA256。原始结构数据不进入 Git 仓库，需要按 `data/README.md` 在运行环境中准备。

公开来源：

- 9E6Y：[RCSB PDB](https://www.rcsb.org/structure/9E6Y)
- 对应论文：[PubMed 40285356](https://pubmed.ncbi.nlm.nih.gov/40285356/)
- Boltz 预测参数：[官方 prediction 文档](https://github.com/jwohlwend/boltz/blob/main/docs/prediction.md)

## 4. 两阶段结构复核

### 第一阶段：5 个独立种子的广泛筛选

默认种子为 `1, 2, 3, 4, 5`，每个种子生成一个构象。对每条候选记录：

- 成功样本数和覆盖的种子数；
- 每次的 iPTM 和复合物置信度；
- VHH 与 PVRIG 的接触残基；
- 与 9E6Y 中 PVRIG–PVRL2 界面的重叠；
- 将预测 VHH 对齐到实验 PVRIG 后，与 PVRL2 占据空间的重叠；
- 原子碰撞、对齐 RMSD 和其它失败标记。

随后按界面接触 Jaccard 与 VHH 构象 RMSD 聚类，评估是否存在跨种子重复出现的主导结合姿态。

默认操作阈值均标记为 `provisional_uncalibrated_operational_thresholds`。例如主导构象簇比例 0.6、至少覆盖 4 个种子，是用于工作流路由的暂定标准，不是生物学真值。

### 第二阶段：高优先候选的深度复核

配置预留 `deep_review_enabled`、`deep_review_candidate_count` 和 `deep_review_diffusion_samples`。第一阶段排名靠前的候选可增加扩散采样，检查优势姿态是否在更充分采样下仍稳定。第二阶段不能把同一模型重复预测当作独立实验，只用于估计模型内部稳定性。

## 5. 三态决策

结构模块不再用单个 iPTM 数字做二元淘汰，而是输出：

- `PASS`：有足够成功样本，且主导姿态与预期竞争界面支持在多个种子中稳定出现；
- `REVIEW`：样本不足、界面不稳定、稳定地指向其它界面，或证据互相矛盾；
- `ERROR`：所有结构样本失败或执行链路错误。

只有 Sequence QC 和 ANARCII 是当前硬门槛。ESM-C 与结构不确定性用于风险提示和复核路由，避免在缺少真实标签时误杀潜在优质候选。

## 6. Pareto 分层排序

本版不把所有性质压缩成一个加权总分。排序方法为 `hierarchical_pareto_then_imgt_cdr_absolute_residue_diversity`：

1. 靶向结合与竞争界面层：优先比较结构集合的预期界面支持、主导姿态稳定性、连续 iPTM、竞争界面覆盖、PVRL2 空间重叠和 NanoBind 亲和力范围代理；
2. 可开发性与免疫风险层：TNP 风险数、NetMHCIIpan strong binder 数；
3. 低优先级天然性层：AbNatiV2 的 VH/VHH nativeness；
4. 在同等优先级下再做序列多样性选择。

这保证“是否可能可靠靶向 PVRIG”先于低优先级的人源性指标。AbNatiV2 仍保留为证据，但不会用一个人为权重压过靶向证据。

## 7. IMGT-CDR 多样性

ANARCII 先做 IMGT 编号并识别 CDR1、CDR2、CDR3。两条序列的多样性距离定义为三个 IMGT 对齐 CDR 中不同残基位置的绝对数量之和；插入、缺失也计为差异。

默认 `minimum_cdr_residue_differences = 1`，表示被选候选之间至少有一个 CDR 残基位置不同。该阈值可在配置中调整。框架区差异不作为主要多样性距离，避免把 CDR 完全相同的序列误判为不同结合家族。

完整输出应保留所有参与测试的候选，并标注：

- 全局排名；
- `PASS / REVIEW / FAIL / ERROR`；
- 最后一条通过候选与第一条未通过候选的边界；
- CDR1、CDR2、CDR3 及总差异；
- 每个模型的原始连续分数、状态和证据链接。

## 8. 缓存与可追溯性

结构缓存位于 `data/interim/boltz2_structure_cache/`。缓存键包含候选序列、靶标、模板、模型参数、种子和相关文件摘要。运行记录保存模型版本、参数、状态、失败原因、原始输出路径和 SHA256。

当模板、数学参数、模型版本或输入序列变化时，缓存必须失效，不能复用旧结论。缓存和运行结果均被 `.gitignore` 排除，不上传候选序列或大型模型资产。

## 9. 运行与验证

```bash
cd /vepfs-mlp2/queue010/20262203012/PULSE_project/DrugDesign-agent-vhh
export PYTHONPATH="$PWD/src"

python3 -m drug_agent_vhh doctor --config config/pvrig_binding_v1.json
python3 -m unittest discover -s tests -v

python3 -m drug_agent_vhh evaluate \
  --input data/processed/bench_mark_blind_20260801/bench_mark_blind_334.fasta \
  --config config/pvrig_binding_v1.json \
  --output runs/bench_mark_blind_multiseed_template_cdr_20260802
```

主要配置文件：`config/pvrig_binding_v1.json`。模型可替换、阈值可调；修改后必须产生新运行目录和配置快照，不覆盖旧结果。

## 10. 已完成的软件验证

- 模板提取、摘要校验和缓存失效逻辑已有单元测试；
- 多种子结构稳定性和仅配置硬门槛的行为已有单元测试；
- IMGT-CDR 绝对残基差异与多样性门槛已有单元测试；
- 影子模型不会改变正式选择结果已有单元测试；
- 当前完整测试集为 62 项，发布前需全部通过。

这些测试验证的是软件行为，不是模型对 PVRIG 结合或阻断的生物学准确率。

## 11. 下一步实验校准

最优先补充同一实验平台的：

1. PVRIG binder 与 non-binder 标签；
2. 单体 VHH 的 SPR/BLI KD 或排序标签；
3. PVRIG–PVRL2 阻断率或 IC50；
4. 适合当前最终分子格式的基础可开发性数据。

有真实标签后再比较 top-k 命中率、优质候选召回、误杀率、校准、稳定性和计算成本，并据此确定结构路由阈值。模型间一致性只能说明模型输出相似，不能证明谁更准确。
