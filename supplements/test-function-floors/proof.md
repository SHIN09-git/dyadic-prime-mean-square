# Uniform projection floors for two multiplicative intervals

We use $\psi(x)=\sum_{p^k\le x}\log p$ and

$$
M_{p,a}(X)=X^{-1-p/2}\int_X^{aX}|\psi(x)-x|^p\,dx.
$$

For $a=2$ we obtain

$$
\liminf_{X\to\infty} M_{1,2}(X)>0.03,\qquad
\liminf_{X\to\infty} M_{2,2}(X)>0.00411.
\tag{1}
$$

For every fixed $a\ge\exp(0.39)$,

$$
\liminf_{X\to\infty} M_{1,a}(X)>0.00046,\qquad
\liminf_{X\to\infty} M_{2,a}(X)>0.00000118.
\tag{2}
$$

These **asymptotic lower bounds** use no RH assumption, by the
classical off-critical-line alternative in §5. The following
**effective assertions** are under RH:

* $M_{2,2}(X)>0.004$ for every real $X\ge1$;
* $M_{2,\exp(0.39)}(X)>10^{-6}$ for every real $X\ge 2^{30}$.

There is no assumption of independence among zeros. The first
inequality of (1) concerns the absolute, not the signed, error.
The lower endpoint of any limiting distribution is not identified here.

## 1. Uniformity over arbitrary phases

Assume RH for now and put $a_\gamma=(1/4+\gamma^2)^{-1/2}$.
Each zero is counted with multiplicity. For complex coefficients of
modulus $a_\gamma$, paired by $z_{-\gamma}=\overline{z_\gamma}$,
consider the real profile

$$
Z_z(t)=\sum_\gamma z_\gamma e^{i\gamma t}.
$$

It converges in $L^2$ on bounded intervals, uniformly in the phase
choices. Here is a useful direct justification. Group frequencies by
$|\gamma-n|\le 1/2$ for integers $n$, assigning ties once.
The total mass $A_n=\sum_{\gamma\text{ in block }n}a_\gamma$
is $O(\log(2+|n|)/(1+|n|))$ by the zero count, hence square-summable.
Expand $e^{i(\gamma-n)t}$ in powers of $t$. For any finite subsum
with block masses $A'_n$, the term of degree $r$ is

$$
\frac{(it)^r}{r!}\sum_n e^{int}
 \sum_{\gamma\text{ in block }n}z_\gamma(\gamma-n)^r.
$$

Its $L^2[-\pi,\pi]$ norm is at most
$\sqrt{2\pi}\|A'\|_{\ell^2}(\pi/2)^r/r!$ by Parseval.
The sum of these bounds tends to zero for frequency tails.
Translation only changes phases. This also shows that limits of
projections can be taken by $L^2$ convergence; no reverse Fatou
inequality is being assumed.

Let $L=\log a$ and $Y_X(t)=(\psi(Xe^t)-Xe^t)/\sqrt{Xe^t}$.
By the symmetric von Mangoldt explicit formula, for $X\ge2$,

$$
Y_X(t)=Z_z(t)-b_X(t),\qquad
z_\gamma=-\frac{X^{i\gamma}}{1/2+i\gamma},\qquad
b_X(t)=\frac{e^{-t/2}}{\sqrt X}
\left(\log(2\pi)+\frac12\log(1-X^{-2}e^{-2t})\right)
$$

almost everywhere. In particular

$$
M_{p,a}(X)=\int_0^L e^{(1+p/2)t}|Y_X(t)|^p\,dt.
$$

## 2. The test and the leakage

Use one of [dyadic.txt](dyadic.txt) and [short.txt](short.txt).
Divide the integers by $10^9$ to obtain $c_k$, indexed in order from
$-K$ to $K$; $(K,L)=(40,\log2)$ or $(16,39/100)$.
Let $\omega=2\pi/L$ and

$$
h(t)=\sum_{k=-K}^K c_k e^{-ik\omega(t-L/2)},\qquad
H(v)=2\sin(vL/2)\sum_{k=-K}^K\frac{(-1)^kc_k}{v-k\omega}.
$$

Then $\int_0^L h(t)e^{ivt}dt=e^{ivL/2}H(v)$, with removable
singularities understood by continuity. The checker verifies that no
interval used in its rational denominators straddles a singularity.
We single out just the first positive zero $\gamma_1$, allowing even
its negative partner to count as leakage. By the reverse triangle
inequality, uniformly over **all** phases,

$$
\left|\int_0^L h Z_z\,dt\right|\ge
\Delta:=a_{\gamma_1}|H(\gamma_1)|
-\sum_{\substack{|\gamma|\le T\\ \gamma\ne\gamma_1}}a_\gamma|H(\gamma)|
-\frac{4B J}{T-K\omega},\quad T=20000,
\tag{3}
$$

where $B=\omega\sum|kc_k|$ and $J=0.000073$.
Indeed, the exact cancellation $\sum(-1)^kc_k=0$
means we may subtract $1/v$ in each denominator expression. For
$|v|>T$, this gives $|H(v)|\le2B/(|v|(|v|-K\omega))$.
Use both signs and $\sum_{\gamma>T}\gamma^{-2}<J$.
The latter follows already at $U=19909$ from the partial summation
formula for $J_0$ in [the preceding supplement, §3](../unique-two-fifths/proof.md).
The bound on the leakage tail is deliberately one-sided.

## 3. Conversion to lower bounds

For the first absolute moment let $V$ be an upper bound for
$\max_{0\le t\le L}e^{-3t/2}|h(t)|$. Then
$\int_0^L e^{3t/2}|Z_z(t)|dt\ge\Delta/V$.
For the second moment put

$$
D=\int_0^L e^{-2t}|h(t)|^2dt,\qquad
P=\int_0^L e^{-2t}h(t)^2dt.
$$

For any real $f$, rotate $h$ by a unimodular constant so that its
pairing with $f$ is nonnegative real, then take the real part of the
rotated function. By Cauchy–Schwarz,

$$
\left|\int_0^L hf\,dt\right|^2
\le\frac{D+|P|}{2}\int_0^L e^{2t} f(t)^2dt.
\tag{4}
$$

The factor follows from $(\Re w)^2=(|w|^2+\Re(w^2))/2$.
Thus the profile lower bounds are $\Delta/V$ and
$2\Delta^2/(D+|P|)$. In particular **no real profile with those
amplitudes can vanish almost everywhere on an interval of length
0.39**; translate the phases to place the interval at the origin.

The same estimates apply to $Y_X$ if the positive margin $\Delta$
is reduced by

$$
E(X)=\frac{1}{\sqrt X}\left(1.838
 \left|\int_0^L e^{-t/2}h(t)\,dt\right|
 +\frac{L\sum |c_k|}{2(X^2-1)}\right),
$$

provided $E(X)<\Delta$. This bounds the pairing with $b_X$ since
$\log(2\pi)<1.838$ and $-\log(1-r)\le r/(1-r)$ for $0\le r<1$.
The expression decreases to zero. Taking lower limits gives (1) and
(2) under RH. Monotonicity in the interval ratio gives all larger
ratios at fixed normalization.

## 4. What the code verifies

The finite data come from the 22,491 disjoint rational brackets of
the baseline. As explained in [§7 of the preceding supplement](../unique-two-fifths/proof.md),
their identification with the actual zeros relies on the upstream
Hardy-Z sign and counting audit, not on a checksum.

[verify.py](verify.py) evaluates (3) using FLINT ball arithmetic.
It computes $D$, $P$ and the half-weight pairing by finite sums, using

$$
\int_0^L e^{-rt-ij\omega t}dt=\frac{1-e^{-rL}}{r+ij\omega}
$$

for integer $j$, with the factors $(-1)^k$ of the centered basis.
For $D$ use $j=k-l$, for $P$ use $j=k+l$, and for the last integral
use $r=1/2$. The maximum bound $V$ is certified on $u=t/L\in[0,1]$:
the vector-valued function $e^{-3Lu/2}h(Lu)$ has second derivative
bounded in norm by

$$
\sum_k |c_k|\left((3L/2)^2+(2\pi k)^2\right).
$$

The difference from its chord on a subinterval of length $d$ is at
most this bound times $d^2/8$ (apply the scalar inequality to every
unit projection). The norm on the chord is bounded by the larger
endpoint norm. The code uses $d=1/2048$ and Horner evaluation;
the modulus of the omitted common phase factor is one.

The following entries are rounded **outwards** from [balls.json](balls.json).

| $L$ | $\Delta$ exceeds | $V$ below | $\Delta/V$ exceeds | $2\Delta^2/(D+\lvert P\rvert)$ exceeds |
|---|---:|---:|---:|---:|
| $\log 2$ | 0.01582916 | 0.527 | 0.030036 | 0.0041138 |
| $0.39$ | 0.00029246 | 0.630 | 0.000464 | 0.000001184 |

The finite-scale version of (4) using $\Delta-E(X)$ gives a lower
bound above $0.004$ from $2^{19}$ onwards in the dyadic case, and above
$10^{-6}$ from $2^{30}$ onwards for length 0.39.
[finite_floor.py](finite_floor.py) checks the remaining dyadic range
$1\le X\le 524288$ without RH, applying the
[integer cell proof, §5](../unique-two-fifths/proof.md) with
$A_0=1,D=250$. All four guarded Bernstein coefficients are positive
in each of the 1,048,574 half-unit cells.

## 5. The unconditional asymptotic conclusion

If RH fails, let $\Theta>1/2$ be the supremum of real parts of
nontrivial zeta zeros. Stechkin and Popov, Theorem 7, give for
any fixed $a>1$ and $\epsilon>0$, eventually,

$$
\int_X^{aX}|\psi(u)-u|du>X^{1+\Theta-\epsilon}.
$$

Take $\epsilon<\Theta-1/2$. It follows that $M_{1,a}(X)\to\infty$,
hence also $M_{2,a}(X)\to\infty$ by Cauchy–Schwarz.
This alternative needs no effective cutoff for (1) or (2).
It gives **no** unconditional explicit cutoff here.

## Context and limits

* S. B. Stechkin and A. Yu. Popov,
  [The asymptotic distribution of prime numbers on the average](https://doi.org/10.1070/RM1996v051n06ABEH003000),
  Russian Math. Surveys 51 (1996), 1025–1092; see Theorem 7 and (9.2)
  on [p. 29 in the Russian original](https://www.mathnet.ru/rus/rm1018).
* R. P. Brent, D. J. Platt and T. S. Trudgian,
  [The mean square of the error term in the prime number theorem](https://doi.org/10.1016/j.jnt.2021.09.016),
  J. Number Theory 238 (2022), 740–762,
  [§4, especially Lemmas 9–10 and the subsequent discussion](https://maths-people.anu.edu.au/~brent/pd/rpb274-final.pdf).
  They used a first-zero projection and obtained the eventual
  $1.86\cdot10^{-4}$ lower bound for the dyadic square mean. The
  projection idea is not new. Here the changes are the explicit
  trigonometric tests, weighted real-part estimate, leakage certificate,
  extension to a shorter interval and the effective finite check.
* T. Tao, [246B Notes 4, Theorem 8](https://terrytao.wordpress.com/2021/02/12/246b-notes-4-the-riemann-zeta-function-and-the-prime-number-theorem/),
  for the symmetric explicit formula.

The coefficient search is untrusted. The assertions rest on the
inequalities and certificates, not a claim of optimality, a priority
claim or a formalization of the new proof.
