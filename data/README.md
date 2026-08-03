# Data layout

```text
raw/        原始附件，只读保存，不在代码中改写
interim/    临时结构、模型中间文件和缓存
processed/  程序可读取的标准化候选与靶标包
outputs/    面向分析的批量结果
```

原始数据、模型权重和大型结构文件不提交到代码仓库。

后续需要同步到远程的数据：

- 标准化84条VHH候选。
- PVRIG与PVRL2 UniProt序列。
- 8X6B、9E6Y结构及结构索引。
- PVRIG–PVRL2界面残基表。

数据同步后应保存SHA256清单，保证远程文件与本地审计版本一致。
