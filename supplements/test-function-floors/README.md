# 误差有多小？两种窗口的下界

[English proof](proof.md) · [FLINT certificate](verify.py) · [Finite continuum check](finite_floor.py) · [Optional search](search.py)

记 $\psi(x)=\sum_{p^k\le x}\log p$，定义

$$
M_{p,a}(X)=X^{-1-p/2}\int_X^{aX}|\psi(x)-x|^p\,dx.
$$

$p=1$ 看绝对误差；$p=2$ 看平方误差。窗口比例 $a$ 越小，要证明误差总有一定大小就越难。

## 两类结论分开读

**不以 RH 为前提的渐近下界：**

| 窗口比例 | 一阶绝对矩下极限大于 | 二阶矩下极限大于 |
|---|---:|---:|
| $a=2$ | 0.03 | **0.00411** |
| 任意固定 $a\ge e^{0.39}\approx1.477$ | 0.00046 | 0.00000118 |

[Brent、Platt、Trudgian 在 2022 年的工作](https://doi.org/10.1016/j.jnt.2021.09.016)给出二倍窗口二阶矩的渐近下界 0.000186，并在 §4 讨论了更换测试函数的可能。这里仍抓住第一个非平凡零点，但用复三角多项式把它和其他频率分开，再利用原始信号是实数这一点，得到更强的投影界。0.00411 是上述已发表常数的 22 倍多，不是精确下极限，也不主张此前无人改进过。

**在 RH 下可以说清起点：**

- 对每个实数 $X\ge1$，都有 $M_{2,2}(X)>0.004$。
- 对每个实数 $X\ge2^{30}$，都有 $M_{2,e^{0.39}}(X)>10^{-6}$。

前一项在 $1\le X\le524288$ 的部分只用整数和有理数，逐段核验，不用 RH。更大的范围用 RH 下的显式公式。如果 RH 不成立，[Stechkin–Popov 定理 7](https://doi.org/10.1070/RM1996v051n06ABEH003000)会让这两种归一化误差最终趋向无穷，因此表内的**渐近**结论仍成立，但该分支没有给出有效起点。

与[同仓上界](../unique-two-fifths/)和[另一项双侧复现下的见证](https://github.com/SHIN09-git/prime-error-moment-oscillation/tree/d5c06d341fd09187743edd4cfcf2c0322a055610/supplements/two-sided-recurrence)合起来，RH 下有

$$
0.00411<\liminf M_{2,2}<0.02174492,\qquad
0.34879143<\limsup M_{2,2}<0.3985.
$$

新推导是计算机辅助证明稿，不是新的 Lean 定理或经过外部独立审稿的结论。

## Reproduce

Use Python 3.10+ and the repository's pinned python-flint package.
From the repository root, verify the actual input brackets first:

~~~sh
python3 -m pip install -r replication/requirements.txt
python3 replication/audit_brackets.py replication/zeros-20000.tsv --bits 192
cd supplements/test-function-floors
python3 verify.py > /tmp/test-function-balls.json
python3 finite_floor.py > /tmp/test-function-cells.json
diff -u balls.json /tmp/test-function-balls.json
diff -u cells.json /tmp/test-function-cells.json
sha256sum -c SHA256SUMS
~~~

The integer check uses the preceding supplement's logarithm sieve;
the FLINT check reuses its pinned rational bracket parser, not the
outcome of the upper-bound optimization. The upper tail for the test
is justified analytically in [proof.md](proof.md).

To try finding other coefficients, optionally use NumPy and SciPy
(tested with 2.3.5 and 1.17.0). The search does not read the archived
coefficients. Floating searches can differ, so only the interval checker
determines acceptance:

~~~sh
d=$(mktemp -d)
OPENBLAS_NUM_THREADS=1 python3 search.py dyadic > "$d/dyadic.txt"
OPENBLAS_NUM_THREADS=1 python3 search.py short > "$d/short.txt"
python3 verify.py --bits 192 --coefficients "$d"
~~~
