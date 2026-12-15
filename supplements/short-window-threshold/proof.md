# A gap with the prescribed zeta amplitudes, and a conditional interval threshold

## 1. Result and assumptions

Write $\psi(x)=\sum_{p^k\le x}\log p$. For $1\le p<\infty$ and $a>1$
write

$$
M_{p,a}(X)=X^{-1-p/2}\int_X^{aX}|\psi(x)-x|^p\,dx.
$$

The hypotheses used for the result about **arithmetic translates** are:

* **RH:** all nontrivial zeta zeros have real part $1/2$;
* **LI:** the positive ordinates of these zeros, listed with multiplicity,
  are linearly independent over the rationals, i.e. every nonzero
  finitely supported integer combination is nonzero. In particular this
  assumes simplicity. We do **not** establish LI.

**Conditional theorem.** Under RH and LI there is a single number $a_*$
with

$$
\exp(1/20)\le a_*<\exp(39/100)
\tag{1}
$$

such that for every finite $p\ge1$,

$$
\begin{aligned}
\liminf_{X\to\infty} M_{p,a}(X)&=0 &&(1<a\le a_*),\\
\liminf_{X\to\infty} M_{p,a}(X)&>0 &&(a>a_*).
\end{aligned}
\tag{2}
$$

The same assertions hold if starts $X$ are restricted to positive
integers. For $a\le a_*$, every positive tolerance is met on a set
of **positive lower logarithmic density** for each fixed $p$.
One sequence of integer starts can be used to get convergence to zero
for all the stated $p$ and all $1<a\le a_*$ simultaneously. This
is not a claim concerning the supremum norm, a particular first hit,
or the exact value of $a_*$.

The key construction is separate from the independence assumption.
It produces a real series with the **given** absolute coefficients
whose sum vanishes almost everywhere on a nontrivial interval.
We first work with freely chosen phases, then explain exactly where
LI is needed.

## 2. Free phases and compactness

For each positive ordinate $\gamma$ let
$w_\gamma=(1/4+\gamma^2)^{-1/2}$. Choose a complex $z_\gamma$
with $|z_\gamma|=w_\gamma$, and set $z_{-\gamma}=\overline{z_\gamma}$.
Let $\mathcal T$ be this product of circles. Consider the real series

$$
Z_z(t)=\sum_\gamma z_\gamma e^{i\gamma t}.
$$

On every bounded interval it converges in every finite $L^p$,
uniformly over $z\in\mathcal T$. Moreover $z\mapsto Z_z$ is continuous
from the product topology into each such space.

Here is a proof that also permits regrouping. In the scaled coordinate
$x=30t$, assign positive $\gamma$ to the integer $n$ with
$30n-15\le\gamma<30n+15$. Reflect the negative frequencies to the
opposite packet, so $|\alpha_\gamma|\le1/2$ for
$\alpha_\gamma=\gamma/30-n$. Ties are assigned by this convention.
There is no central zero. Denote the packets by $I_n$.
Their masses $A_n=\sum_{\gamma\in I_n}w_\gamma$ satisfy
$A_n=O(\log(2+|n|)/(1+|n|))$ by the zero-count estimate in §5.
In particular they belong to $\ell^q$ for every $q>1$.

For a finite subsum with packet masses $A'_n$, expand the offset
exponentials to express it as the sum over $r\ge0$ of

$$
\frac{(ix)^r}{r!}\sum_n e^{inx}
      \sum_{\gamma\in I_n} z_\gamma\alpha_\gamma^r
$$

with only the selected terms in the inner sums. For any positive
integer $k$, put $q=2k/(2k-1)$. The normalized $L^{2k}$ norm of a
trigonometric polynomial on $[-\pi,\pi]$ is at most the $\ell^q$
norm of its coefficients: take the $k$-th power and use Parseval and
Young's convolution inequality. Thus the sum of the term norms is at
most $\exp(\pi/2)\|A'\|_{\ell^q}$. This tends to zero for tails.
The argument is unaffected by translation, which only changes phases.
Restriction and Hölder give all finite $p\ge1$. Uniform limits of
continuous finite sums give continuity. In particular there is no
assumption of pointwise convergence for an arbitrary choice of phases.

## 3. A sufficient condition for an exact gap

Put $\delta=3/4$ and on $[-\pi,\pi]$ define

$$
\chi(x)=
\begin{cases}
1 & (|x|\le\delta),\\
2-|x|/\delta & (\delta<|x|\le2\delta),\\
0 & (2\delta<|x|\le\pi).
\end{cases}
$$

Define the continuous-frequency transform
$\widehat\chi(s)=(2\pi)^{-1}\int_{-\pi}^\pi\chi(x)e^{-isx}dx$.
For integers $j$, take even nonnegative majorants $h_j$ of
$\sup_{|s-j|\le1/2}|\widehat\chi'(s)|$. For each packet set

$$
B_n=\sum_{\gamma\in I_n}w_\gamma|\alpha_\gamma|,\qquad
C_0=A_0,\qquad C_n=A_n-2\max_{\gamma\in I_n}w_\gamma\quad(n\ne0).
$$

We will prove in §§4–5 that $C_n>0$ for every $n$ and

$$
\sum_{m\in\mathbb Z}h_{n-m}B_m < 0.94 C_n.
\tag{3}
$$

**Claim.** These inequalities imply that some $Z_z(t)$ vanishes
almost everywhere on $|t|\le1/40$.

To prove this, let $U_n=\sum_{\gamma\in I_n}z_\gamma$ and
$U(x)=\sum_n U_n e^{inx}$. Both $U$ and $Z_z(x/30)$ are in
$L^2[-\pi,\pi]$. Consider the function

$$
V(x)=U(x)+\chi(x)(Z_z(x/30)-U(x)).
$$

Its $n$-th Fourier coefficient is

$$
V_n=U_n+\sum_m\sum_{\gamma\in I_m}z_\gamma
 \left(\widehat\chi(n-m-\alpha_\gamma)-\widehat\chi(n-m)\right).
\tag{4}
$$

The correction is bounded in absolute value by the left side of
(3), by the mean value estimate. The series of corrections converges
absolutely, uniformly in phases for fixed $n$. Formula (4) follows
first for finite packets and then by $L^2$ convergence. In particular
each coefficient is continuous in all the phase controls below.

We describe those controls so that $V_n$ points outwards on each
boundary. The central packet has a single real parameter $u_0\in[-1,1]$.
Use
$z_\gamma=w_\gamma(u_0+i\sqrt{1-u_0^2})$ for its positive ordinates
and conjugate phases for the negatives. Then $U_0=A_0u_0$.

For $n>0$, let $u_n$ vary in the closed unit disk and choose distinct
unit complex numbers $\xi_\gamma$ in that packet. For a fixed number
$r_n<1$ close enough to 1, put

$$
z_\gamma=w_\gamma\frac{\xi_\gamma+r_n u_n}
 {1+r_n\overline{u_n}\xi_\gamma},\qquad\gamma\in I_n.
\tag{5}
$$

The fraction is continuous on the disk and has modulus one. On
$|u_n|=1$, we can arrange uniformly that

$$
\Re(\overline{u_n}U_n)>0.97 C_n.
\tag{6}
$$

Indeed, along any sequence $r_n\uparrow1$ and any convergent
subsequence of boundary parameters with limit $\zeta$, all the unit
fractions tend to $\zeta$ except possibly the one with
$\xi_\gamma=-\zeta$. That one can cost at most twice its own mass
relative to perfect alignment. Thus the liminf of the smallest radial
component is at least $C_n$. Compactness of the unit circle and
finiteness of each packet justify (6); the radii need not be uniform
in $n$. Reflect phases for negative packets. Equation (3) now gives
$\Re(\overline{u_n}V_n)>0$ on every individual boundary, with
$u_0 V_0>0$ at the two ends of the real interval.

For any $N$, fix all parameters above $N$ at zero and apply Brouwer's
fixed point theorem on the product of the interval and $N$ disks
to the continuous map with coordinates

$$
u_n\longmapsto \operatorname{proj}_{D_n}(u_n-V_n),
\qquad 0\le n\le N,
$$

where $D_n$ is the corresponding disk or interval and the projection
is Euclidean. A boundary coordinate of a fixed point would have
$u_n-V_n=\lambda u_n$ with $\lambda\ge1$, contradicting the strict
outward sign. Every fixed coordinate is therefore interior and
$V_n=0$ for $0\le n\le N$. The remaining controls being zero
does not remove their frequencies from (4).

Extract a diagonal subsequence in the countable compact product as
$N\to\infty$. Coordinate continuity gives $V_n=0$ for every $n\ge0$,
and reflection gives the negative coefficients too.
Fourier uniqueness in $L^2$ gives $V=0$ almost everywhere. On the
plateau $\chi=1$ this is $Z_z(x/30)$, proving the claim. Its interval
has length $2\delta/30=1/20$ in the original coordinate.

## 4. Certified kernel bounds

The following choices work for $j=0,\ldots,14$, in thousandths:

~~~text
82 175 177 136 36 41 30 10 9 5 5 8 7 6 6
~~~

For $|j|\ge15$ set $h_j=3/(2j^2)$. Use even reflection.
They satisfy

$$
\sum_{j\in\mathbb Z}h_j<1.6,\qquad h_j\le 1.5/j^2\quad(j\ne0).
\tag{7}
$$

Indeed $\widehat\chi(s)=(\cos(\delta s)-\cos(2\delta s))/(\pi\delta s^2)$
away from zero. Its derivative has modulus at most
$(3+4/(\delta |s|))/(\pi s^2)$, sufficient for $|j|\ge15$.
For the finite table [verify_packets.py](verify_packets.py) uses
an integer Taylor calculation. Up to sign, $\pi\widehat\chi'(s)$ is

$$
\int_0^{2\delta} x\chi(x)\sin(sx)\,dx .
$$

For the odd powers $k=1,3,\ldots,95$ the corresponding moment is

$$
\int_0^{2\delta} x^{k+1}\chi(x)\,dx
=\frac{\delta^{k+2}(2^{k+3}-1)}{(k+2)(k+3)}.
$$

The sine remainder contributes at most $22^{96}/96!$ here because
$|sx|\le14.5\cdot1.5<22$ and $\int x\chi(x)dx<1$ on that half.
The mesh spacing is $1/512$. The second derivative of
$\widehat\chi$ is bounded by $(2\delta)^3/(3\pi)<0.36$,
so add $0.36/1024$ to the nearest sample bound after division by
$\pi$. All polynomial values use a common integer denominator.
For the norm in (7) we bound $\sum_{j>14}j^{-2}$ by $1/14$.

## 5. Certified row bounds, including the infinite tail

Here we give details of (3). Write

$$
N(v)=\frac{v}{2\pi}\left(\log\frac{v}{2\pi}-1\right)+\frac78+Q(v),
\qquad |Q(v)|\le0.28\log v\quad(v\ge2\pi)
$$

by Brent–Platt–Trudgian, Corollary 1. Left limits give the same
estimate for the count strictly below $v$, useful for our half-open
packets. Define $b(x)=(0.06\log x+0.13)/x$ for $x\ge1$.

For $m\ge32$ integrate $|v/30-m|$ against the counting measure on
$[30m-15,30m+15)$. Its ordinary integral there is $30/4$.
The error from $Q$ is bounded by $0.56\log(30m+15)$: the two endpoint
heights sum to 1 and the total variation is 1. Therefore

$$
B_m \le \frac{(30/(8\pi))\log((30m+15)/(2\pi))
       +0.56\log(30m+15)}{30m-15} \le b(m).
\tag{8}
$$

Use $30/(8\pi)<1.194$, the upper log shifts $1.58$ and $3.42$
relative to $\log m$, and $30m-15\ge(30-15/32)m$.
In particular $B_m\le0.14 W_m$, with
$W_m=(1+\log(1+|m|))/(1+|m|)$. For $0\le m<32$ this last bound
is checked directly by replacing the numerator of $W_m$ by the
smaller harmonic sum $\sum_{j=1}^{m+1}1/j$. Reflect for negative $m$.

For $n\ge500$ the packet count is at least

$$
\frac{30}{2\pi}\log\frac{30n-15}{2\pi}-0.56\log(30n+15)
\ge 4.21\log n+5.43.
$$

Use $30/(2\pi)>4.77$, a lower shift $1.54$ in the first logarithm
and an upper shift $3.42$ in the second. Since the smallest weight
is at least $1/(30n+16)$ and the largest at most $1/(30n-15)$,

$$
C_n\ge\frac{4.21\log n+5.43}{30n+16}-\frac2{30n-15}
>\frac{0.14\log n+0.11}{n}.
\tag{9}
$$

To control the convolution at $n\ge500$, first sum over $|m|\ge n/2$.
The decreasing function $b$ gives $B_m\le b(n)$ for $|m|\ge n$.
For $n/2\le m<n$ use
$b(m)\le b(n)n/m\le b(n)(1+2(n-m)/n)$.
For $-n<m\le-n/2$ use $2b(n)$, noting that $n-m\ge3n/2$.
From (7) this part is bounded by

$$
b(n)\left(1.6+\frac{3(1+\log n)}{n}
                  +\frac{1.5}{1.5 n-1}\right).
$$

For $|m|<n/2$ we have $h_{n-m}\le6/n^2$. By the integral test
$\sum_{|m|<n/2} W_m\le(1+\log n)^2$, so the remaining part is at most

$$
\frac{0.84(1+\log n)^2}{n^2}.
$$

In units of $C_n$, the two contributions sum to less than
$0.515(1.6+0.046)+0.09<0.94$. The numerical inequalities follow
at 500 using $6.2<\log500<6.22$ and persist since the bounding ratios
decrease. This also bounds rows $n\le-500$.

It remains to handle $0\le n<500$. For these outputs the checker uses
the positive ordinates in packets $0,\ldots,666$, all below $19995$.
The inherited disjoint rational brackets at scale $Q_0=10^{10}$
are verified not to straddle a packet boundary. For a bracket
$[l/Q_0,r/Q_0]$ it bounds the weight using the endpoints of
$2Q_0/\sqrt{4v^2+Q_0^2}$ for integer $l\le v\le r$.
It uses integer square roots and outward rounding at scale $10^{18}$,
and an upper endpoint for the absolute displacement factor.
The mass and displacement in packet zero are doubled for both signs;
its capacity is the whole mass. For higher packets the lower
capacity uses a lower mass and an upper largest weight.

For the omitted $|m|\ge667$, (8) gives $B_m\le b(667)<0.0008$.
Here $|n-m|\ge168$, so by (7) the entire omitted contribution is at
most $0.0008\cdot3/167$. Even with this overestimate all 500 ratios
are less than $0.55$; see [rows.json](rows.json).
This completes the only packet-specific inputs to the fixed point argument.

## 6. The threshold and its transfer

Let $L_*$ be the supremum of lengths $L\ge0$ for which some
$Z_z$ is zero almost everywhere on $[0,L]$. Translation is absorbed
into phases. By §3, $L_*\ge1/20$. By the uniform first-zero projection
of the [preceding test-function supplement, §§2–3](../test-function-floors/proof.md),
every free-phase profile has a nonzero pairing on $[0,0.39]$.
Vanishing on $[0,L]$ is a closed condition in $(z,L)$ by §2:
use $L^2$ convergence on a common bounded interval and continuity
of the integral in its endpoint. Compactness of $\mathcal T$ therefore
gives a profile vanishing on $[0,L_*]$ and $L_*<0.39$.

For each finite $p\ge1$ the functional

$$
\mathcal J_{p,L}(z)=\int_0^L e^{(1+p/2)t}|Z_z(t)|^p\,dt
$$

is continuous on the compact product and attains its minimum.
The minimum is zero exactly when $L\le L_*$, independently of $p$.
Its maximum is finite and positive for $L>0$; for example two
profiles differing by flipping a single paired phase cannot both
vanish on a positive interval since their difference is a nonzero
sinusoid.

Now assume RH. The symmetric explicit formula and the convergence in
§2 identify the arithmetic error, almost everywhere, as

$$
\frac{\psi(Xe^t)-Xe^t}{\sqrt{Xe^t}}
= Z_{z(X)}(t)-
 \frac{e^{-t/2}}{\sqrt X}\left(\log(2\pi)
     +\tfrac12\log(1-X^{-2}e^{-2t})\right),\quad
z_\gamma(X)=-\frac{X^{i\gamma}}{1/2+i\gamma}.
$$

The correction tends uniformly to zero on each such interval.
Thus $M_{p,\exp L}(X)-\mathcal J_{p,L}(z(X))\to0$.
In particular a positive free-phase minimum is already a lower
bound on the lower limit under RH alone.

To go the other way we now use LI. Every nonconstant character on a
finite positive-frequency torus, evaluated at $z(X)$ normalized by
its fixed moduli, is a constant of modulus one times $X^{i\lambda}$
for some $\lambda\ne0$. Its average under $dX/X$ up to $Y$,
divided by $\log Y$, tends to zero. So does the integer average with
weights $1/n$: the difference between the sum of $n^{i\lambda-1}$
and the corresponding integral is bounded in $Y$ by integrating
the absolute derivative. Trigonometric approximation gives
equidistribution in every finite torus, for both types of starts.
Every nonempty open subset of the product contains an open cylinder
with positive measure, which therefore has positive lower logarithmic
visitation density.

Consequently the arithmetic lower limit equals the free minimum.
Taking $a_*=\exp L_*$ proves (1)–(2), including the endpoint.
For simultaneous convergence choose integer starts tending to
infinity whose phases converge coordinatewise to a single vanishing
profile at $L_*$. The same sequence works for every finite $p$ by §2.
No linear relation is tested, inferred or ruled out by the finite data.

## 7. Interpretation, references and audit boundaries

Stechkin and Popov proved a two-sided order estimate on RH for
the first absolute moment for $a\ge2$. Immediately after (8.2)
they raised the possibility of the same order for every $a>1$.
The conclusion here is an **incompatibility under the extra LI
hypothesis**, not an unconditional disproof. In particular it does
not show that RH alone decides every short interval, nor that an
actual finite prime-counting function equals its main term on a
whole interval.

* S. B. Stechkin and A. Yu. Popov,
  [The asymptotic distribution of prime numbers on the average](https://doi.org/10.1070/RM1996v051n06ABEH003000),
  Russian Math. Surveys 51 (1996), 1025–1092.
  See Corollary 9, (8.2), and the sentence immediately following it,
  [Russian original, printed page 29](https://www.mathnet.ru/rus/rm1018).
* R. P. Brent, D. J. Platt and T. S. Trudgian,
  [The mean square of the error term in the prime number theorem](https://doi.org/10.1016/j.jnt.2021.09.016),
  [Corollary 1](https://maths-people.anu.edu.au/~brent/pd/rpb274-final.pdf).
* T. Tao, [246B Notes 4, Theorem 8](https://terrytao.wordpress.com/2021/02/12/246b-notes-4-the-riemann-zeta-function-and-the-prime-number-theorem/),
  for the symmetric explicit formula.
* J. Kaczorowski and O. Ramaré,
  [Almost periodicity of some error terms in prime number theory](https://doi.org/10.4064/aa106-3-6),
  Acta Arith. 106 (2003), 277–297, for context on almost periodicity.
  The block proof in §2 is included to cover arbitrary independent
  phase choices, not just arithmetic translates.
* [Upstream zero brackets and audit](https://github.com/SHIN09-git/dyadic-prime-mean-square/tree/1cea164bd25696723c376c48aaa677fbea7ea188/replication).

The numerical files certify explicit inequalities, not the fixed
point theorem, RH, LI, the analytic transfer or any claim to priority.
The optional finite demo is not used in the proof.
