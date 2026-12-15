# 二阶均方误差只穿过一次 0.4

**计算机辅助证明稿。** 把黎曼猜想（RH）作为解析前提。有限区间那一步不需要 RH；没有把新结论说成 Lean 已验证或经过外部评审。

[English proof](proof.md) · [Global certificate](certificate.py) · [Banded Schur check](schur.cpp) · [Finite continuum check](finite.py)

设 $\psi(x)=\sum_{p^k\le x}\log p$。考察把区间从 $X$ 移到 $2X$ 时，素数幂加权计数与主项的偏差有多大：

$$
M(X)=\frac1{X^2}\int_X^{2X}(\psi(x)-x)^2\,dx,\qquad X\ge1.
$$

## 结果

在 RH 下，所有实数起点中，**只有一个** $X_*$ 满足 $M(X_*)=0.4$，且

$$
10.0607453642259972<X_*<10.0607453642259973.
$$

在它之前 $M(X)>0.4$，在它之后 $M(X)<0.4$。因此若只看正整数，最后一个超过 0.4 的起点是 **10**，并非一个天文数字。这不意味着 $M$ 一直在下降。

还得到 $\limsup_{X\to\infty} M(X)<0.3985$，把[基线稿](https://github.com/SHIN09-git/dyadic-prime-mean-square/tree/1cea164bd25696723c376c48aaa677fbea7ea188)的 0.441968 收紧了。[另一项双侧复现研究](https://github.com/SHIN09-git/prime-error-moment-oscillation/tree/d5c06d341fd09187743edd4cfcf2c0322a055610/supplements/two-sided-recurrence)给出同一上极限大于 0.34879143。**精确上极限仍未知**；本目录的证明不依赖那项下界。

## 为什么能说「之后都不会再超过」

1. **小尺度，逐段而非逐点。** 从 1 到 524288，按半单位切成 1,048,574 段。在每段里，积分减去 $0.4X^2$ 是三次多项式。整数误差包络与 Bernstein 系数确定整段符号；唯一有根那段用导数和两个有理端点隔离。无需 RH。
2. **大尺度，保留相位。** 旧稿把零点成对贡献逐项取绝对值。这里改用不对称的带限窗口，保留低处 44,982 个带符号零点之间的相位关系。整数消元核验一个带状矩阵不等式，有限部分小于 0.391。
3. **无限尾部，不丢跨界项。** 用移位 Poisson 核控制高处的贡献，把一高一低的零点对也包进去，得到小于 0.0075 的上界。再把显式公式中的修正项加回，对所有 $X\ge524288$ 得到 $M(X)<0.4$。这一步和上一项合起来用到了 RH。

## Reproduce

From the repository root, first check the inherited rational zero brackets.
The pinned Python dependency is only needed for that upstream audit.
The finite continuum check can run by itself, offline, with Python 3.10+.

~~~sh
python3 -m venv /tmp/dyadic-audit
/tmp/dyadic-audit/bin/python -m pip install -r replication/requirements.txt
/tmp/dyadic-audit/bin/python replication/audit_brackets.py replication/zeros-20000.tsv --bits 192
~~~

Then run this supplement. Use a C++17 compiler supporting signed 128-bit integers.
The two main Python scripts here require only the standard library.

~~~sh
cd supplements/unique-two-fifths
g++ -O3 -std=c++17 schur.cpp -o /tmp/dyadic-schur
python3 certificate.py --schur /tmp/dyadic-schur > /tmp/dyadic-global.json
python3 finite.py > /tmp/dyadic-finite.json
diff -u global.json /tmp/dyadic-global.json
diff -u finite.json /tmp/dyadic-finite.json
sha256sum -c SHA256SUMS
~~~

The archived diagonal is an integer witness, not trusted solver output.
To search for a **different** one without reading it, optionally run
the following with NumPy and SciPy installed (tested with NumPy 2.3.5
and SciPy 1.17.0; allow a few GiB). The search uses the same fixed window
but does not verify it. Any replacement diagonal must pass the exact
checker; optimizer diagnostics or floating-point agreement are not enough.
The floating search can vary across platforms.

~~~sh
OPENBLAS_NUM_THREADS=1 python3 rebuild.py > /tmp/dyadic-other.txt
python3 certificate.py --schur /tmp/dyadic-schur --diagonal /tmp/dyadic-other.txt
~~~

The upstream Hardy-Z audit, this supplement's integer checks and
the analytic proof have distinct roles. A checksum is not a verification
of the zeros. The original Lean project is unchanged.
