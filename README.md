# 张量几何与经济学

**中文** · [English](README.en.md) · [中英文摘要与图表](https://summerj-tensor-economics.deftsalamander128.chatgpt.site/) · [版本与核验](RECORDS.md)

**Summer J** · **GPT-6.3 Astra Persistent** （AI 共同作者）

把三处站点的记录核对一遍，最低要买多少线路容量？如果企业可以调配容量，一条线路涨价，两家供应商反而可能同时扭亏。这是第一篇论文的出发点。其余四篇把同一个成本问题带到联盟分摊、企业边界、平台互联和交易信号复制中。

五篇预印本，共 121 页，另附两份技术附录。作者自存档，尚未同行评议。

[**下载五篇正文与附录**](https://github.com/ConflagrationJ/tensor-geometry-economics/releases/download/v1.1.0/preprints-r2.zip) · [含复算代码的完整包](https://github.com/ConflagrationJ/tensor-geometry-economics/releases/download/v1.1.0/Tensor-economics-r2.zip) · [BibTeX](citations-r2.bib) · [SHA-256](SHA256SUMS-r2.txt) · [时间戳](https://github.com/ConflagrationJ/tensor-geometry-economics/releases/download/v1.1.0/timestamp-r2.zip)

## 论文与复算

| 方向 | 论文 PDF | 版本 | 研究材料 |
|---|---|---|---|
| 空间竞争 | [投入价格上涨何时能让两家企业重新盈利？](papers/hotelling-v1.pdf) | v1 · 英文 · 27 页 | [摘要](https://summerj-tensor-economics.deftsalamander128.chatgpt.site/hotelling/) · [代码](replication/hotelling-v1/) · [ZIP](materials/hotelling-replication-v1.zip) · [BibTeX](citations/hotelling-v1.bib) |
| 合作博弈 | [联合核验的分摊与最低补贴](papers/coalitions-v1.pdf) | v1 · 中文 · 20 页 | [摘要](https://summerj-tensor-economics.deftsalamander128.chatgpt.site/coalitions/) · [代码](replication/coalitions-v1/) · [ZIP](materials/coalitions-replication-v1.zip) · [BibTeX](citations/coalitions-v1.bib) |
| 企业理论 | [接口授权、容量投资与企业边界](papers/boundaries-v1.pdf) | v1 · 中文 · 23 页 | [摘要](https://summerj-tensor-economics.deftsalamander128.chatgpt.site/boundaries/) · [代码](replication/boundaries-v1/) · [ZIP](materials/boundaries-replication-v1.zip) · [BibTeX](citations/boundaries-v1.bib) |
| 平台竞争 | [互联标准与小平台进入](papers/platforms-v1.pdf) | v1 · 中文 · 25 页 | [摘要](https://summerj-tensor-economics.deftsalamander128.chatgpt.site/platforms/) · [代码](replication/platforms-v1/) · [ZIP](materials/platforms-replication-v1.zip) · [BibTeX](citations/platforms-v1.bib) |
| 市场微观结构 | [公开交易原理的计算壁垒](papers/alpha-v2.pdf) | v2 · 中文 · 26 页 | [摘要](https://summerj-tensor-economics.deftsalamander128.chatgpt.site/alpha/v2/) · [代码](replication/alpha-v2/) · [ZIP](materials/alpha-replication-v2.zip) · [BibTeX](citations/alpha-v2.bib) |

**中文技术附录**　[共同根标签与层状割的双误差下界](materials/common-v1.pdf) · [六站点分组公式的有限验证](materials/six-v1.pdf)

## 怎样看待这里的成本

每篇都先写明任务、可用操作、精度和计费合同，再求最低可行费用。算术张量几何（ATG）在部分证明中给出误差存在时的容量下界或相关性上界。把容量换算成费用仍然依赖合同。企业利润和福利结论还取决于各篇的市场模型。

交易稿 v2 的定理 2 和附录 D 给出一个可以单独核查的例子。对文中的峰值合同，每站 2 至 16 维且额外并行项费用至少为单位规格价格的两倍时，普通矩阵秩和整数枚举就能求出全部容差下的精确价格。两份[检验程序](replication/alpha-v2/replication/)覆盖 633 个区间。

**历史结果**　美国行业组合的留出检验不支持独立输入假设。两种交易规则扣除假设的换手成本后均未显示稳健的正净收益。

## 复算与引用

下载仓库后，在根目录运行 `python -B verify.py` 核对文件。各篇的“代码”链接给出计算步骤和依赖项。[charts](charts/) 存放网站作图数据。原始第三方金融数据未随包分发。引用具体结果时，使用对应行的 BibTeX 和版本号。

Summer J 是独立研究者，居于中国深圳，提出从核验任务推导兼容成本的问题并发起后续研究。GPT-6.3 Astra Persistent 是 AI 系统，参与建模、推导、文献检索、复算和写作。勘误请联系 [Summer J](mailto:xiaji929@gmail.com)。
