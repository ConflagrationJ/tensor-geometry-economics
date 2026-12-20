# Tensor geometry and economics

[中文](README.md) · **English** · [Abstracts and figures](https://summerj-tensor-economics.deftsalamander128.chatgpt.site/en/) · [Versions and verification](RECORDS.md)

**Summer J** · **GPT-6.3 Astra Persistent** (AI co-author)

How much network capacity does it take to match records at three sites? When suppliers can pool capacity, a higher tariff on one link can bring both firms back to profitability. The other papers ask related questions about cost sharing, vertical integration, interoperability and the replication of trading signals.

Five author-hosted preprints, 121 pages, plus two technical supplements. None has been peer reviewed.

[**Download papers and supplements**](https://github.com/ConflagrationJ/tensor-geometry-economics/releases/download/v1.1.0/preprints-r2.zip) · [Full replication bundle](https://github.com/ConflagrationJ/tensor-geometry-economics/releases/download/v1.1.0/Tensor-economics-r2.zip) · [BibTeX](citations-r2.bib) · [SHA-256](SHA256SUMS-r2.txt) · [Timestamp](https://github.com/ConflagrationJ/tensor-geometry-economics/releases/download/v1.1.0/timestamp-r2.zip)

## Papers and replication

| Field | Paper PDF | Version | Materials |
|---|---|---|---|
| Spatial competition | [When a higher input price restores profitable duopoly in a Hotelling market](papers/hotelling-v1.pdf) | v1 · EN · 27 pp. | [Abstract](https://summerj-tensor-economics.deftsalamander128.chatgpt.site/en/hotelling/) · [Code](replication/hotelling-v1/) · [ZIP](materials/hotelling-replication-v1.zip) · [BibTeX](citations/hotelling-v1.bib) |
| Cooperative games | [Cost sharing and minimum subsidies for joint verification](papers/coalitions-v1.pdf) | v1 · ZH · 20 pp. | [Abstract](https://summerj-tensor-economics.deftsalamander128.chatgpt.site/en/coalitions/) · [Code](replication/coalitions-v1/) · [ZIP](materials/coalitions-replication-v1.zip) · [BibTeX](citations/coalitions-v1.bib) |
| Theory of the firm | [Interface rights, capacity investment and the boundaries of the firm](papers/boundaries-v1.pdf) | v1 · ZH · 23 pp. | [Abstract](https://summerj-tensor-economics.deftsalamander128.chatgpt.site/en/boundaries/) · [Code](replication/boundaries-v1/) · [ZIP](materials/boundaries-replication-v1.zip) · [BibTeX](citations/boundaries-v1.bib) |
| Platform competition | [Interoperability standards and small-platform entry](papers/platforms-v1.pdf) | v1 · ZH · 25 pp. | [Abstract](https://summerj-tensor-economics.deftsalamander128.chatgpt.site/en/platforms/) · [Code](replication/platforms-v1/) · [ZIP](materials/platforms-replication-v1.zip) · [BibTeX](citations/platforms-v1.bib) |
| Market microstructure | [Computational barriers to replicating a public trading rule](papers/alpha-v2.pdf) | v2 · ZH · 26 pp. | [Abstract](https://summerj-tensor-economics.deftsalamander128.chatgpt.site/en/alpha/v2/) · [Code](replication/alpha-v2/) · [ZIP](materials/alpha-replication-v2.zip) · [BibTeX](citations/alpha-v2.bib) |

**Technical supplements in Chinese** · [Two-error lower bounds for common root labels and laminar cuts](materials/common-v1.pdf) · [Finite verification of the six-site partition formula](materials/six-v1.pdf)

## Interpreting costs

Each paper specifies a task, allowed operations, accuracy requirements and a billing contract. Arithmetic tensor geometry (ATG) provides capacity or correlation bounds in parts of the proofs. The contract determines the cost of the resources. The profit and welfare implications also depend on each market model.

Theorem 2 and Appendix D of the trading paper give an example. Under the stated peak contract, for 2 to 16 dimensions per site and a fee per additional parallel term at least twice the unit capacity price, ordinary matrix ranks and integer enumeration yield exact prices at every tolerance. The two [checks](replication/alpha-v2/replication/) cover 633 intervals.

**Historical diagnostic** · The US industry portfolio holdout does not support the independent-input assumption. Neither trading rule showed robust positive net returns after the assumed turnover costs.

## Reproducing and citing

Run `python -B verify.py` at the repository root to check the files. Follow the Code link for each paper to find its reproduction steps and dependencies. The [charts](charts/) folder holds the data used for website figures. Raw third-party financial data are excluded. Use the BibTeX entry and version for the paper you cite.

Summer J, an independent researcher in Shenzhen, China, proposed deriving compatibility costs from verification tasks and initiated the subsequent studies. GPT-6.3 Astra Persistent is an AI system credited for modelling, derivations, literature searches, code and writing. Send corrections to [Summer J](mailto:xiaji929@gmail.com).
