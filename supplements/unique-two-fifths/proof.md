# A single crossing of two fifths for the dyadic PNT mean square

This is a computer-assisted argument, not a Lean theorem. It assumes RH
(the critical-line property for every nontrivial zero), but no simplicity
or linear-independence hypothesis. The finite-range part does **not**
assume RH. Throughout, zeros are counted with multiplicity.

## Statement

Write $\psi(x)=\sum_{p^k\le x}\log p$ and

$$
M(X)=X^{-2}\int_X^{2X}(\psi(x)-x)^2\,dx,\qquad X\ge 1.
$$

Under RH there is exactly one $X_*$ in this domain with $M(X_*)=2/5$.
More precisely,

$$
10.0607453642259972<X_*<10.0607453642259973.
$$

For $1\le X<X_*$ one has $M(X)>2/5$, and for $X>X_*$ one has
$M(X)<2/5$. Also

$$
\limsup_{X\to\infty} M(X) < 0.3985.
$$

A finite integer certificate proves the crossing and sign assertions for
$1\le X\le 524288$. The unbounded range is handled analytically with a
different finite certificate. The second assertion about the upper limit
is not an identification of the limit superior.

## 1. A majorant with complex Fourier data

Let $\ell=\log 2$, $c=31/50$, $K=90$, $R=K+1=91$,
and $\Lambda_0(v)=(1-|v|)_+$. The pairs in
[window.txt](window.txt) give real and imaginary parts of $y_m$, in
units of $1/S$ with $S=10^{12}$, for $0\le m\le K$. Put
$y_{-m}=\overline{y_m}$ and extend by zero. Define

$$
P(\theta)=\sum_{m=-K}^K y_m e^{-im\theta},\qquad
W(t)=\operatorname{sinc}^2((t-c)/2)P(t-c),\qquad
F(v)=\sum_{m=-K}^K y_m\Lambda_0(v-m).
$$

Here $\operatorname{sinc}(z)=\sin(z)/z$, extended by continuity at zero.
The integer checker proves

$$
P\ge 0\ \text{everywhere},\qquad W(t)\ge e^{2t}\quad(0\le t\le\ell).
$$

In the convention $\widehat W(v)=\int_{\mathbb R}W(t)e^{ivt}\,dt$,

$$
\widehat W(v)=2\pi e^{icv}F(v).
$$

Indeed, the squared sinc is the Fourier integral of $\Lambda_0$,
by multiplying two integrals over $[-1/2,1/2]$. Thus $W$ is integrable,
$F$ vanishes outside $(-R,R)$, and $F(-v)=\overline{F(v)}$.
The **complex** Fourier values allow an asymmetric window. Bounding
their effects one pair at a time would lose useful phase information.

For any finitely supported coefficients $z_\gamma$ on the signed zero
ordinates with $|z_\gamma|\le a_\gamma=(1/4+\gamma^2)^{-1/2}$, put
$q_\gamma=e^{ic\gamma}z_\gamma$. We have

$$
\int_0^\ell e^{2t}\left|\sum_\gamma z_\gamma e^{i\gamma t}\right|^2dt
\le 2\pi\sum_{\gamma,\eta}\overline{q_\gamma}q_\eta F(\eta-\gamma).
\tag{1}
$$

An omitted zero is simply assigned coefficient zero. This observation
will let us apply uniform bounds to arbitrary finite cutoffs.

## 2. The finite form: keep the phases

Take $T=20000$. The inherited bracket audit gives 22,491 positive
ordinates below $T$ and their rational enclosures; see §7. Denote by
$G$ the corresponding list of 44,982 signed ordinates. The entries of
[diagonal.txt](diagonal.txt), divided by $10^7$, are $\lambda_\gamma$
in increasing positive order, reflected to the negative ordinates.
The banded checker proves, on the **true** ordinates,

$$
\operatorname{diag}(\lambda_\gamma)_{\gamma\in G}
  -[F(\eta-\gamma)]_{\gamma,\eta\in G}\succ 0.
\tag{2}
$$

It follows that the part of (1) with both indices in $G$ is at most

$$
B_{\rm low}=4\pi\sum_{0<\gamma\le T}\frac{\lambda_\gamma}{1/4+\gamma^2}
< 0.391.
\tag{3}
$$

This step is a dual certificate for a phase optimization, **not** a
claim that the optimizing phases can arise from one translate of the
explicit formula. The search used trial phases and positive diagonal
majorants; neither convergence of an optimizer nor an assumption on the
attainability of those phases enters the proof.

## 3. A Poisson-kernel estimate for the tail

Put $U=T-R=19909$, $a=5/2$ and $p_a(x)=a/(a^2+x^2)$.
The pairs $(m,d)$ of [poisson.txt](poisson.txt) give shifts $v=m/2$
and positive coefficients $b_v=d/S$. The checker verifies $0\le v\le R$,
$\sum b_v<1.695$ and

$$
|F(r)|\le G_0(r):=\sum_v \frac{b_v}{2}
\left(p_a(r-v)+p_a(r+v)\right)\qquad(r\in\mathbb R).
\tag{4}
$$

For a real $u>U$ and $|v|\le R$ we claim

$$
\sum_{\eta}p_a(u+v-\eta)
\le \frac12\log\frac{u}{2\pi}+0.21.
\tag{5}
$$

The sum is over *all* signed nontrivial zero ordinates. To see this,
set $s=3+it$, $t=u+v$. For
$\xi(s)=\tfrac12s(s-1)\pi^{-s/2}\Gamma(s/2)\zeta(s)$, the left side is
$\Re(\xi'/\xi)(s)$ by RH and the paired Hadamard product.
In detail, $\xi(1/2+z)$ is even of order one, has no zero at zero,
and its product grouped at $\pm i\gamma$ is a constant times
$\prod_{\gamma>0}(1+z^2/\gamma^2)$. The pairing cancels the genus-one
factors and evenness removes the remaining linear exponential. The
absence of the central zero follows also from the alternating eta
series at $1/2$. Differentiation gives the asserted identity.

The logarithmic derivative is

$$
\frac1s+\frac1{s-1}-\frac12\log\pi
 +\frac12\frac{\Gamma'}{\Gamma}(s/2)+\frac{\zeta'}{\zeta}(s).
$$

On $\Re s=3$ the last term has modulus at most
$\sum_{n\ge2}(\log n)n^{-3}<0.2$ by the Euler product. The check uses
the first ten integers and the decreasing tail integral from 10,
$(\log 10+1/2)/200$. For $z=x+iy$ with $x,y>0$,

$$
\left|\frac{\Gamma'}{\Gamma}(z)-\log z\right|
\le \int_0^\infty |(z+w)^{-2}|\,dw \le \frac{\pi}{2y}.
$$

Indeed use the limit of $\log n-\sum_{j=0}^{n-1}1/(z+j)$ and compare
the sum with the integral of $1/(z+w)$ on each unit interval.
For $z=s/2$ the extra terms, beyond
$\tfrac12\log(u/(2\pi))+0.2$, are bounded above by

$$
\frac{R}{2U}+\frac{9}{4(U-R)^2}
 +\frac{\pi}{2(U-R)}+\frac{2}{U-R}<0.01.
$$

Here $\log(t/u)\le R/U$ and $\log(1+9/t^2)\le9/t^2$.
This proves (5).

Now every pair left out of (3) with nonzero weight has
$\max(|\gamma|,|\eta|)>T$ and $|\eta-\gamma|<R$.
Consequently **both** moduli exceed $U$, including for mixed pairs.
For each signed row with $u=|\gamma|>U$,

$$
a_\gamma a_\eta\le \frac{1}{u(u-R)}
 \le \frac{1}{(1-R/U)u^2}
$$

on the support. Extend the remaining positive kernel sum to all columns
and use (4) and (5); negative rows give the same estimate by reflection.
This counts ordered pairs, so no further factor of two for ordering
is needed. The part outside the finite square in (1) is bounded above by

$$
B_{\rm high}=\frac{4\pi\sum b_v}{1-R/U}
 \left(\tfrac12 J_1+0.21J_0\right)<0.0075,
\tag{6}
$$

where $J_0,J_1$ are upper bounds for
$\sum_{\gamma>U}\gamma^{-2}$ and
$\sum_{\gamma>U}\gamma^{-2}\log(\gamma/(2\pi))$ respectively.
They follow by partial summation from Brent–Platt–Trudgian,
Corollary 1, namely

$$
N(x)=\frac{x}{2\pi}\left(\log\frac{x}{2\pi}-1\right)+\frac78+Q(x),
\qquad |Q(x)|\le A\log x,\quad A=0.28,\quad x\ge2\pi.
$$

Use the right-continuous count, taking right limits at jumps if needed.
For $H=\log(U/(2\pi))$, $L=\log U$ one can take

$$
J_0=\frac{H+1}{2\pi U}+\frac{A}{U^2}(2L+1/2),
$$

$$
J_1=\frac{H^2+2H+2}{2\pi U}
+\frac{A}{U^2}\left(2LH+(L+H)/2+1/2\right).
$$

For a decreasing weight $f$, the error is at most
$A L f(U)+A\int_U^\infty\log x\,|f'(x)|\,dx$.
For the second weight use $2\log(x/(2\pi))-1\le 2\log(x/(2\pi))$.
The checker rounds $H$ up to $8.07$ and $L$ up to $10$.
It also obtains $\sum_\gamma a_\gamma^2<0.047$ by adding $2J_0$
to the finite square sum. Overlap from $U$ to $T$ is harmless.

## 4. From the corrected form to the actual mean square

Set $C=B_{\rm low}+B_{\rm high}<0.3985$.
By (1)–(6), the squared $L^2([0,\ell],e^{2t}dt)$ norm of every
symmetric finite sum

$$
S_Y(t)=-\sum_{|\gamma|\le Y}
 \frac{X^{i\gamma}e^{i\gamma t}}{1/2+i\gamma}
$$

is at most $C$. The von Mangoldt explicit formula says that, for almost
every $t$, with $x=Xe^t>1$,

$$
\frac{\psi(x)-x}{\sqrt{x}}=\lim_{Y\to\infty} S_Y(t)-b_X(t),
\quad b_X(t)=\frac{e^{-t/2}}{\sqrt X}
 \left(\log(2\pi)+\frac12\log(1-X^{-2}e^{-2t})\right).
$$

Hence $M(X)$ is the squared weighted norm of the displayed left side.
For $X\ge2$, $\|b_X\|^2\le\log^2(2\pi)/X$ since
$\int_0^\ell e^t dt=1$. The part of $b_X$ with the shrinking logarithm
has norm at most $1/(2\sqrt X(X^2-1))$. For the constant part we use
oscillation rather than just Cauchy–Schwarz:

$$
\left|\int_0^\ell e^{3t/2} S_Y(t)\,dt\right|
\le (2^{3/2}+1)\sum_\gamma a_\gamma^2
<3.829\cdot0.047.
$$

Indeed each integral of an exponential has denominator
$3/2+i\gamma$ of modulus at least $|1/2+i\gamma|$.
Expanding $\|S_Y-b_X\|^2$ and applying Fatou's lemma yields

$$
M(X)\le C+
\frac{2\log(2\pi)\,3.829\cdot 0.047}{\sqrt X}
+\frac{1}{\sqrt X(X^2-1)}+\frac{\log^2(2\pi)}{X}.
\tag{7}
$$

This gives the claimed upper limit. For $X\ge 2^{19}$, using
$\log(2\pi)<1.838$ and $\sqrt X>724$, the right side is below $2/5$.
No quantitative error constant in a truncated explicit formula is needed.

## 5. Finite continuum check, independent of RH

The separate script [finite.py](finite.py) uses no zeros. In this section
write $B=2^{128}$, $D=5$, $A_0=2$ and $E=2^{19}$. A sieve lists
all prime powers through $2E$. For $p=2^k(1+w)/(1-w)$, i.e.
$w=(p-2^k)/(p+2^k)\in[0,1/3]$, use

$$
\log p=k\log 2+2\operatorname{atanh}(w),\qquad
\log 2=2\operatorname{atanh}(1/3).
$$

Compute a lower integer approximation to $2B\operatorname{atanh}(w)$.
Begin with $\lfloor Bw\rfloor$, multiply each time by
$\lfloor Bw^2\rfloor/B$, rounding down, and take 43 terms,
rounding the divisions by the odd denominators down before doubling.
The error in each scaled odd power is below 2 by induction:
$e_{j+1}\le 1+1/3+e_j/9$. Each scaled summand before doubling
therefore loses less than 3. The missing tail, in the scaled doubled
sum, is at most $(9/4)B\,3^{-87}<1$. Thus the error in one log part
is below $2^9$, and that in a scaled prime logarithm below $2^{14}$.
Since at most $2^{20}$ increments occur and
$0\le\psi(x)\le2^{20}\log(2^{20})<2^{24}$, replacing $\psi$ by
$\widetilde\psi$ changes each squared integrand by less than
$2^{-65}$ uniformly. In particular, the same error bound holds for
one-sided limits within cells.

Let $P_j=B\widetilde\psi(j)$ and
$B_j=24 B^2\int_0^{j/2}(\widetilde\psi(x)-x)^2\,dx$.
On $X=(k+u)/2$, $0\le u\le1$, put $a=kB-2P_{\lfloor k/2\rfloor}$
and $b=2kB-2P_k$. Then

$$
24 D B^2\left(\int_X^{2X}(\widetilde\psi(x)-x)^2\,dx
 -(A_0/D) X^2\right)=c_0+c_1u+c_2u^2+c_3u^3,
$$

with

$$
\begin{aligned}
c_0&=D(B_{2k}-B_k)-6 A_0 B^2 k^2,\\
c_1&=D(6b^2-3a^2)-12 A_0 B^2 k,\\
c_2&=D(12bB-3aB)-6 A_0 B^2,\\
c_3&=7 D B^2.
\end{aligned}
$$

These formulas follow by integrating over the two moving endpoints.
In one iteration the left cumulative value increases by
$3a^2+3aB+B^2$, the right by $6b^2+12bB+8B^2$.
For the **true** polynomial the error in value is bounded by
$24 D B^2 X 2^{-65}$. The derivative error with respect to $u$ is
bounded by $24 D B^2(3/2)2^{-65}$ on each open cell.
The common guard in the script replaces $X$ or $3/2$ by $E$.

Three times the four Bernstein coefficients on $[0,1]$ are
$3c_0,3c_0+c_1,3c_0+2c_1+c_2,3(c_0+c_1+c_2+c_3)$.
All have strictly positive sign beyond the guard for $2\le k<20$,
and strictly negative sign for $21\le k<2E$. In the sole remaining
cell $k=20$, the derivative coefficients
$c_1,c_1+c_2,c_1+2c_2+3c_3$ are strictly negative beyond the guard.
This proves strict decrease of the **scaled difference**, not of
$M$ in general. Evaluating the cubic at the two stated endpoints
with $X$ replaced by 11 in the value error gives opposite strict signs.
Continuity closes the argument on $[1,E]$.

## 6. Details of the integer window checks

[certificate.py](certificate.py) uses rational arithmetic, apart from
fixed-point integer arithmetic and a call to [schur.cpp](schur.cpp).
There is no numerical optimizer in the checker.

* For elementary constants we use alternating arctangent bounds in
  Machin's identity and positive Taylor partial sums of exponentials.
* In the window checks use fixed-point scale $D_0=10^{30}$.
  For $0\le x\le4$, generate the first 73 scaled powers
  $D_0x^j/j!$ by rounding each multiplication by $x/j$ down.
  The accumulated loss in any term is at most
  $\sum_{r\ge0}4^r/r!=e^4<81$. The residual series costs less
  than one unit since $2D_0 4^{73}<73!$.
  Alternating these terms, or dividing the even terms by the next odd
  integer and alternating, bounds the errors in sine, cosine, sinc and
  the real exponential by $10^4/D_0$ each. Signs of negative arguments
  are handled by parity.
* For $P$ use complex Horner evaluation in $z=e^{i\theta}$ with
  coefficients $\overline{y_m}$ for $m\ge1$; then take twice the
  real part of the positive-degree piece and add $y_0$.
  Here $|y_m|\le1$ and the exact partial values have norm at most 90.
  At each step the previous absolute error is multiplied by at most
  $1+2\cdot10^4/D_0$ and increased by at most
  $(90\cdot2\cdot10^4+2)/D_0$. Even after final multiplication,
  doubling, and the sinc square and exponential operations
  (use $|P|\le181$ and $|\operatorname{sinc}|\le1$), the guard
  $10^{12}/D_0$ suffices.
* A twice differentiable function with $|f''|\le M$ differs from its
  endpoint chord on a length $h$ interval by at most $Mh^2/8$.
  For $P$ on $[-4,4]$ (more than a full period), and for
  $W(t)-e^{2t}$ on $[0,0.693148]$, we may take
  $20+2\sum_{m=0}^K(m+1)^2(|\Re y_m|+|\Im y_m|)$.
  Use the triangle representation of the squared sinc, of total mass
  one and frequencies in $[-1,1]$, and $4e^{1.4}<20$.
  Adaptive bisection accepts an interval only when its two rounded
  endpoint values clear the error and chord guards.
* For (4) replace $|F|$ on each unit interval by the chord of the
  upward-rounded endpoint moduli, using convexity of the norm.
  The comparison is checked at spacing $1/64$ on $[0,R]$ with a
  chord guard $\sum b_v/(4a^3\,64^2)$: indeed
  $|p_a''(x)|\le 2/a^3$. Each rational kernel value is rounded down.
  Reflection and the vanishing of $F$ outside the band finish the check.

## 7. Details of the matrix certificate

The baseline TSV and the ordered bracket hash are pinned, not taken as
mathematical proof of the inputs. The separate upstream audit checks
opposite Hardy-Z signs on each disjoint interval
$[(m_j-1)/Q,(m_j+2)/Q]$, $Q=10^{10}$, and the total count at
20,000. The excluded next bracket is above this cutoff. Thus every
positive ordinate up to the cutoff is covered precisely once, and the
symmetric grid uses $\pm m_j/Q$. This finite check is independent
of any assumption of simplicity outside the table.

The C++ code works in units of $1/S$. The interpolant has Lipschitz
constant at most 1, checked using the sum of the absolute real and
imaginary increments. Moving either argument to its grid point costs
at most $2/Q$; rounding real and imaginary parts contributes less
than $2/S$ more per entry. There are at most 192 neighbors on either
side (including a check of grid gaps within $4/Q$ of the band edge).
Thus lowering the diagonal by
$2\cdot192(4/Q+2/S)$ dominates the entire Hermitian input error,
by the maximum absolute row sum. The constant diagonal value $y_0$
itself is exact.

Order the rows by signed ordinate. At a positive scaled pivot $p$,
write its upper off-diagonal entries as $f_a$.
The Schur update of the remaining scaled matrix subtracts
$\overline{f_a}f_b/p$. Real and imaginary divisions truncate toward
zero. If there are $m$ possible following neighbors, subtract another
$2m$ scaled units on their diagonals: the Hermitian rounding error
on that block has norm at most $2m$. Hence each rounded next matrix
is below the exact Schur complement in the positive-semidefinite
order. Positivity of all pivots proves (2) by backwards induction.
The neighbors form a consecutive interval; every pair in it was
already inside the band. The code also checks this nesting explicitly.

Entries are guarded by $10^{15}$, products and differences use signed
128-bit integers (at most $2\cdot10^{30}$ before pivot division), and
conversion back to 64-bit is checked. The checker never divides by a
nonpositive pivot. The reported minimum pivot is an audit diagnostic,
not a lower bound for the smallest eigenvalue. The finite trace and
square-sum bounds use the **lower** ends of the positive brackets and
upward rounding of each positive summand to the $10^{-20}$ grid.

## Sources and scope

* [Baseline manuscript and data, pinned commit](https://github.com/SHIN09-git/dyadic-prime-mean-square/tree/1cea164bd25696723c376c48aaa677fbea7ea188).
  The earlier squared-sinc argument gives $0.441968$ for the upper limit.
  The signed band certificate, tail envelope, finite crossing and
  effective cutoff here are a separate supplement.
* R. P. Brent, D. J. Platt and T. S. Trudgian, [The mean square of the
  error term in the prime number theorem](https://doi.org/10.1016/j.jnt.2021.09.016),
  J. Number Theory 238 (2022), 740–762; [author PDF](https://maths-people.anu.edu.au/~brent/pd/rpb274-final.pdf),
  in particular Corollary 1 for the counting bound.
* T. Tao, [246B Notes 4](https://terrytao.wordpress.com/2021/02/12/246b-notes-4-the-riemann-zeta-function-and-the-prime-number-theorem/),
  especially Theorem 8 for the symmetric explicit formula and the
  discussion of the completed function.
* NIST, [DLMF 5.7.6](https://dlmf.nist.gov/5.7.E6), for the digamma series.

This does not alter the baseline Lean project or supply a Lean proof of
the new argument. The certificate checks explicit inequalities, not RH,
the classical analytic identities, the zero-count theorem or the
correctness of FLINT. No priority claim or independent human review
is asserted.
