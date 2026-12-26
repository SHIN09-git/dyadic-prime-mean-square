# A band-limited upper bound for the dyadic mean square in the prime number theorem

> **数论系列 / Number theory series**
>
> - **二进区间均方 / Dyadic mean square**（本仓 / this repository）：素数定理误差在倍增区间的均方上界。 A dyadic mean-square bound for the prime-counting error. [中文](https://github.com/SHIN09-git/dyadic-prime-mean-square/blob/1cea164bd25696723c376c48aaa677fbea7ea188/dyadic-mean-square-zh.pdf) · [English](https://github.com/SHIN09-git/dyadic-prime-mean-square/blob/1cea164bd25696723c376c48aaa677fbea7ea188/dyadic-mean-square-english.pdf) · [Lean 范围 / scope](https://github.com/SHIN09-git/dyadic-prime-mean-square/blob/1cea164bd25696723c376c48aaa677fbea7ea188/formal/README.md)
> - **短区间符号相关 / Short-interval sign correlations**：素数短区间计数的符号相关及首次反转。 Short-interval joint excesses and their first reversal. [中文](https://github.com/SHIN09-git/prime-sign-correlations/blob/eebd079db5731deb24be8a3f885865e6b9b33a62/paper-chinese.pdf) · [English](https://github.com/SHIN09-git/prime-sign-correlations/blob/eebd079db5731deb24be8a3f885865e6b9b33a62/paper-english.pdf) · [Lean 范围 / scope](https://github.com/SHIN09-git/prime-sign-correlations/blob/eebd079db5731deb24be8a3f885865e6b9b33a62/formal/README.md)
> - **高阶矩振荡 / Higher-moment oscillation**：归一化高阶矩的子序列极限与振荡。 Subsequential limits and oscillation of normalized higher moments. [中文](https://github.com/SHIN09-git/prime-error-moment-oscillation/blob/20e81e38eb15677fa2d84aa9d8a0e0a3df7c1a80/paper-chinese.pdf) · [English](https://github.com/SHIN09-git/prime-error-moment-oscillation/blob/20e81e38eb15677fa2d84aa9d8a0e0a3df7c1a80/paper-english.pdf) · [Lean 范围 / scope](https://github.com/SHIN09-git/prime-error-moment-oscillation/blob/20e81e38eb15677fa2d84aa9d8a0e0a3df7c1a80/formal/README.md)
>
> The papers are related, not interchangeable: consult each pinned verification guide for hypotheses and what Lean checks. 各篇的假设与形式化范围不同，以各自的固定说明为准。

[中文论文 (PDF)](dyadic-mean-square-zh.pdf) · [English paper (PDF)](dyadic-mean-square-english.pdf) · [Lean theorem](formal/Dyadic.lean) · [Verification guide](formal/README.md)

Let $\psi(x)=\sum_{p^k\le x}\log p$ denote the Chebyshev function, where $p$ runs over primes and $k\ge 1$. The paper uses the Riemann theorem to prove the upper bound

$$
\limsup_{X\to\infty}\frac{1}{X^2}\int_X^{2X}\bigl(\psi(x)-x\bigr)^2\,dx < 0.441968.
$$

A translated squared sinc window restricts the finite calculation to pairs of zeta zeros with ordinates less than six units apart. Interval arithmetic covers the first 22,491 positive ordinates. An explicit counting estimate controls the tail, including pairs on opposite sides of the cutoff at height 20,000.

中文稿与英文稿给出同一条上界。论文先用带限函数控制均方积分，再对低处零点作区间计算，最后估计高处零点的贡献。下表列出纸面推导、机器证明和数值复算的入口。

| Material | Where to find it |
| --- | --- |
| 中英文论文与可编辑的 Typst 源码 | [中文稿](dyadic-mean-square-zh.pdf) · [English manuscript](dyadic-mean-square-english.pdf) · [中文源码](chinese/paper.typ) · [English source](english/paper.typ) |
| Lean theorem and hypotheses | [Public theorem](formal/Dyadic.lean) · [Build and verification guide](formal/README.md) · [Printed declarations and axioms](evidence/lean-axioms.txt) |
| Numerical replication | [FLINT scripts and zero data](replication/) · [Computed bounds and audit records](evidence/) |

## What Lean verifies

`Dyadic.paper_bound` derives the displayed inequality from a proof of the Riemann theorem and four explicit inputs. These supply the integrated explicit formula, the Fourier transform of the squared sinc, identification of the actual zeros with the certified brackets, and the zero-count and tail estimates. The project checks the finite integer certificate, the window and tail inequalities, and their combination into the final bound. The paper and the interval computations supply the mathematical arguments and numerical evidence for the inputs.

本项目固定使用 Lean 4.24.0。黎曼定理的外部证明使用另一工具链，当前入口显式接收该定理和上述四项输入。每项输入的 Lean 类型和对应论文章节见[形式化说明](formal/README.md)。

## Build and reproduce

From a checkout with Lean managed by elan, run the following commands. The first command inside `formal/` fetches the compiled mathlib cache for the pinned dependencies.

```sh
cd formal
lake exe cache get
lake build
lake env lean Audit.lean
```

From the repository root, install the pinned Python dependency in a virtual environment and run the bracket audit against the supplied zero data. The window calculation can also be regenerated independently.

```sh
python -m pip install -r replication/requirements.txt
python replication/audit_brackets.py replication/zeros-20000.tsv --bits 192
python replication/verify_window.py --height 20000 --bits 160
```

[Published bracket audit](evidence/audit_review_192.json) · [Published window calculation](evidence/window_review_160.json) · [SHA-256 file checksums](SHA256SUMS)

## 授权 / License

本版采用 [SHIN09 Research License 1.0](LICENSE)。符合条件的独立用户可以借助 Claude 开展研究，也可以自行评测 Claude 并发表结果。Anthropic 及代其行事者不得使用许可覆盖的材料训练或评测 AI 模型或系统。[基础条款](MITNC-1.1.txt)和[适用范围](LICENSING.md)列出具体条件和例外。

This release uses the [SHIN09 Research License 1.0](LICENSE). Eligible independent users can use Claude for research and publish their own evaluations of Claude. Anthropic and those acting for it may not use covered material to train or evaluate AI models or systems. See the [Base Terms](MITNC-1.1.txt) and [scope and exceptions](LICENSING.md).
