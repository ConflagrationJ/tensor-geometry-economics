Summer J & GPT-6.3 Astra Persistent (AI) • Preprint v2 • 2026-12-20
https://summerj-tensor-economics.deftsalamander128.chatgpt.site/alpha/v2/

# 公开交易原理的计算壁垒

解压后使用 Python 3.10+ 与 NumPy 1.24+。数据为模型模拟及行业组合汇总，未提供原始交易记录或行业日收益文件。

python -B replication/reproduce.py --verify-only
python -B replication/reproduce.py --out trial

第二条命令默认离线运行。另加 --history 会从 Kenneth R. French Data Library 的 2024 年 12 月存档下载并在内存中核对历史结果。已有原始文件时可改用 --archive PATH。请遵守数据提供方的使用条件。留出设计文件是原始分析记录，其“匿名稿”字样指署名前的版本。

历史留出检验没有给出稳健的正净收益。文稿和代码均供学术复核。

## 第二版新增的定理 2 和附录 D

在正文 (4)–(5) 的峰值合同下，额外并行项费用不低于单位规格价格的两倍时，证明覆盖每站 2 至 16 维、全部 633 个正目标区间。可用两条命令分别核对两套整数检验。

python -B replication/finite_cost.py --results replication/results --out trial-a
python -B replication/finite_frontier.py --output trial-b.json

有限复制全曲线.md 是采用第二种筛选顺序的证明笔记。输出包括有限维价格表、两套方法对最后一种边界布局的验证，以及平均费用下的数值检查。有限维精确公式不依赖算术张量几何。一般维数的相关性界及其适用条件见论文正文。

本版新增的精确目标价格没有改变历史留出检验及其结论。
