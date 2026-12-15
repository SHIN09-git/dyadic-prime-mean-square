# 素数误差的短窗口：把可保证的区间从 5% 扩到 15%

**关于真实素数的结论有前提：RH 与 LI。** LI 指黎曼 ζ 函数所有正零点纵坐标（计重数）在有理数上线性无关。也可以用[正文 §6](proof.md) 较弱的分包秩条件替代 LI。这里没有证明这些前提。

对 $\psi(x)=\sum_{p^k\le x}\log p$ 和任意有限阶 $p\ge1$，考察

$$
X^{-1-p/2}\int_X^{aX}|\psi(x)-x|^p\,dx .
$$

在 RH 与 LI 下，[前文](../short-window-threshold/) 已说明各阶共享一个临界比例。这里把它的范围缩到

$$
\exp(4\pi/87)\ \le a_*<\ \exp(0.39),\qquad
1.15539\ldots\le a_*<1.47698\ldots .
$$

也就是说，**现在连 $[X,1.15X]$ 都能保证下极限为零**，而 $[X,1.5X]$ 的下极限严格为正。前者还能让所有有限阶沿同一串整数起点一起趋零。这不表示任何有限区间的误差处处为零，精确分界点也仍然未知。

新做法先在目标区间之外重新延拓，把每三个频格中的一个串扰项精确消掉。再把同一频包中位于中心两边的零点按偏移大小配对，赋予共同相位，让偏移造成的主要干扰先互相抵消。程序核的是这套解析构造的余量，不是从数值上猜到了一串足够大的整数。

[英文推导](proof.md) · [纯整数及有理数检查器](verify.py) · [复跑结果](rows.json) · [秩条件的来由](../packet-rank/)

## 复核

本目录的程序只用 Python 3 标准库和同分支前文代码。原始零点表的核验及上端点另需仓库固定版本的 FLINT。从仓库根目录运行：

~~~sh
python3 -m pip install -r replication/requirements.txt
python3 replication/audit_brackets.py replication/zeros-20000.tsv --bits 192
python3 supplements/test-function-floors/verify.py --bits 192
cd supplements/paired-gap
sha256sum -c SHA256SUMS
python3 -B verify.py | diff -u rows.json -
~~~

脚本复核 500 个非负输出行的显式界和其余无穷尾部所需的数值不等式。它不证明不动点论证、秩假设或从自由相位向真实素数的转移。
