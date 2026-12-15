# 窗口缩短时，素数误差有没有一条共同分界线？

**条件性研究稿。** 关于真实素数的短窗口结论同时假设 RH 和 LI。LI 指所有正零点纵坐标（计重数）在有理数上无关；这里没有证明 LI。下述结论不是无条件反例，也不是外部评审或 Lean 已核验的定理。

[English argument](proof.md) · [Packet certificate](verify_packets.py) · [Integer output](rows.json) · [Optional finite illustration](demo.py)

## 结论

对 $\psi(x)=\sum_{p^k\le x}\log p$，记

$$
M_{p,a}(X)=X^{-1-p/2}\int_X^{aX}|\psi(x)-x|^p\,dx.
$$

若 RH 和 LI 都成立，存在**同一个**比例 $a_*$，目前夹在

$$
e^{0.05}\le a_*<e^{0.39},\qquad\text{约为 }1.0513\text{ 至 }1.4770.
$$

- 当 $1<a\le a_*$，任一有限阶 $p\ge1$ 的下极限都是 **0**，而且可以沿同一串正整数起点一起趋于 0。
- 当 $a>a_*$，每个这样的下极限都**严格为正**。

例如，$[X,1.05X]$ 属于第一种，$[X,1.5X]$ 属于第二种。**精确分界点还不知道。** 下极限为零不是说某个有限区间内素数误差恒为零。

[Stechkin 和 Popov 1996 年原文](https://www.mathnet.ru/rus/rm1018)第 29 页，推论 9 的 (8.2) 后，提出在 RH 下，一阶绝对误差也许对每个固定 $a>1$ 都能保持同阶。这里表明，这一期待与额外的 LI 假设不能同时成立。

## 关键区别

先把零点想成一组频率固定、音量也固定的声部，只能调整各自的相位。把频率分组，用不动点定理同时调节这些组，可以让叠加信号在**整段**时间上几乎处处为零。整数程序只负责证明这个构造所需的估计。它没有搜索出一个能做到这件事的有限整数起点。

然后才用 LI：它允许真实素数误差在对数坐标中的平移逼近这些自由相位。没有这一步，自由相位的构造不能自动变成素数结论。另一端由[测试函数下界](../test-function-floors/)排除过长的静默段。

## Reproduce

Run from the branch containing the preceding two supplements. The new
packet verifier is pure Python 3.10+; the upstream check and the upper
endpoint use the pinned FLINT package. From the repository root:

~~~sh
python3 -m pip install -r replication/requirements.txt
python3 replication/audit_brackets.py replication/zeros-20000.tsv --bits 192
python3 supplements/test-function-floors/verify.py --bits 192
cd supplements/short-window-threshold
python3 verify_packets.py > /tmp/packet-rows.json
diff -u rows.json /tmp/packet-rows.json
sha256sum -c SHA256SUMS
~~~

Optional, with NumPy:

~~~sh
OPENBLAS_NUM_THREADS=1 python3 demo.py
~~~

The demo drops high packets and solves the remaining low coefficient
equations numerically. In one run the sampled RMS on the plateau fell
from about 0.00771 with 8 positive-index packets to 0.000954 with 128.
That is an illustration of finite cancellation only. It is not proof
of an infinite gap, convergence of this iteration, an arithmetic
translate, or the independence assumption.
