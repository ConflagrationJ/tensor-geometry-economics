# 版本与核验 · Versions and verification

GitHub 标签用于区分合集。论文以各自的版号和 BibTeX 为准。下表时间来自[作者网站](https://summerj-tensor-economics.deftsalamander128.chatgpt.site/#versions)的公开与部署记录，均为北京时间。

Git tags identify collections. Each paper keeps its own version number. Times refer to releases on the author website, in UTC+8.

| GitHub | 作者网站 · Author website | 内容 · Contents | 校验 · Verification |
|---|---|---|---|
| [v1.0.0](https://github.com/ConflagrationJ/tensor-geometry-economics/releases/tag/v1.0.0) | 2026-12-20 18:08:21 | [首发五篇 v1 · All five v1 papers](preprints-v1.zip) | [Manifest](SHA256SUMS.txt) · [FreeTSA](timestamp-v1.zip) |
| [v1.1.0](https://github.com/ConflagrationJ/tensor-geometry-economics/releases/tag/v1.1.0) | 2026-12-20 18:21:26 | [四篇 v1，交易稿 v2 · Trading paper revised](preprints-r2.zip) | [Manifest](SHA256SUMS-r2.txt) · [FreeTSA](timestamp-r2.zip) |

交易稿从 [v1](papers/alpha-v1.pdf) 的 24 页增至 [v2](papers/alpha-v2.pdf) 的 26 页。修订增加定理 2、附录 D 和两套整数检验。[v1 代码](replication/alpha-v1/)和 [v2 代码](replication/alpha-v2/) 均可复算。历史检验结论未变。

The trading paper adds Theorem 2, Appendix D and two integer checks. The four other manuscripts, both technical supplements and all website chart data remain unchanged. The trading chart uses the same v1 CSV in both versions.

## 核验文件 · Check files

从仓库根目录运行命令。需要 Python 3.10 或以上版本。脚本离线核对文件、合包内容、时间戳包中的原清单和展开的复算文件。运行各篇数值计算的说明见对应目录的 README。

Run the command at the repository root using Python 3.10 or later. It verifies file contents offline, including the unpacked code against the archives. To reproduce numerical results, follow each package’s README.

~~~sh
python -B verify.py
~~~

## 核验时间戳 · Check timestamps

解压相应的时间戳包，按其中的 README 说明独立核对 [FreeTSA](https://www.freetsa.org/index_en.php) 的根证书，然后在解压目录运行下列命令。验证无需在系统中安装根证书。

Extract the relevant timestamp ZIP. Check its root certificate against the issuer independently and run the command from the extracted directory. The timestamp covers the exact bytes of the manifest, including line endings.

**v1.0.0**

~~~sh
openssl ts -verify -data SHA256SUMS.txt -in manifest.tsr -CAfile cacert.pem
~~~

**v1.1.0**

~~~sh
openssl ts -verify -data SHA256SUMS-r2.txt -in manifest.tsr -CAfile cacert.pem
~~~

[RFC 3161](https://www.rfc-editor.org/rfc/rfc3161.html) 时间戳记录清单摘要的签发时间。它无法单独证明首次公开时间、作者身份、学术优先权或论文正确性。

The timestamp attests to the manifest digest at issuance. It does not establish when the papers first became public, priority, authorship or correctness.
