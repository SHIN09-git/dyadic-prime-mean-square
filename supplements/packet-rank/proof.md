# Free control with linked frequencies: packet rank in place of full LI

This argument continues the [short-window threshold note](../short-window-threshold/proof.md),
referred to below as the packet note. It does **not** prove a rank
hypothesis for the zeta zeros. In particular, the numerical work
verifies tolerances for loss of control, not the actual rational ranks.

## 1. Statements

Assume RH. List the positive zero ordinates $\Gamma$ with multiplicity;
by a subset of labels we mean a subset of that indexed list.
For width $d>0$ write

$$
P_n(d)=\{\gamma>0:(n-1/2)d\le\gamma<(n+1/2)d\},
\qquad N_n(d)=|P_n(d)|,\qquad n\ge0.
$$

For finite lists $E$ let $r(E)$ be the dimension over $\mathbb Q$ of
the span of the listed real numbers. Use the moments

$$
M_{p,a}(X)=X^{-1-p/2}\int_X^{aX}|\psi(x)-x|^p\,dx,\qquad 1\le p<\infty.
$$

**Theorem A (arithmetic threshold on RH).** There exists
$1\le a_{\rm ar}<\exp(0.39)$ such that, for every finite $p\ge1$,
the lower limit as $X\to\infty$ of $M_{p,a}(X)$ is zero for
$1<a\le a_{\rm ar}$ and is positive for $a>a_{\rm ar}$.
This includes integer starts. The zero regime may be empty if
$a_{\rm ar}=1$. No independence assumption is needed for this
dichotomy itself.

**Theorem B (explicit sufficient rank condition).** Take $d=30$
and abbreviate $P_n=P_n(30)$ and $N_n=N_n(30)$.
Suppose that for every finite set $J$ of nonnegative packet indices,

$$
r\!\left(\bigcup_{n\in J}P_n\right)\ge
\sum_{n\in J}\bigl(N_n-\lfloor N_n/q_n\rfloor\bigr),\quad
q_n=\begin{cases}8 & n<500,\\25& n\ge500.\end{cases}
\tag{1}
$$

Then $a_{\rm ar}\ge\exp(1/20)$, the same explicit lower endpoint
as under full LI in the packet note. Condition (1) concerns **all finite
unions**, not just individual packets or initial segments. The arithmetic
threshold itself need not equal the free-phase threshold.

**Theorem C (eventual majority).** Suppose that for some $d>0$,
$\rho>1/2$ and $n_0$, every finite set
$J\subset\{n_0,n_0+1,\ldots\}$ satisfies

$$
r\!\left(\bigcup_{n\in J}P_n(d)\right)
\ge \rho\sum_{n\in J}N_n(d).
\tag{2}
$$

Then $a_{\rm ar}>1$. This qualitative conclusion permits arbitrary
relations among the discarded finite initial labels. A sufficient
condition for (2) is

$$
N(T)-r(\Gamma\cap(0,T])=O(\log T).
\tag{3}
$$

In particular, a finite-dimensional space of rational relations is
allowed. Conversely, on RH, a positive lower limit for the normalized
absolute first moment for **every** ratio $a>1$ would imply

$$
\limsup_{T\to\infty}
\frac{N(T)-r(\Gamma\cap(0,T])}{\log T}=\infty .
\tag{4}
$$

This is a necessary condition, not a converse characterization.

## 2. The actual phase hull

For $\gamma>0$ put $d_\gamma=-1/(1/2+i\gamma)$,
$w_\gamma=|d_\gamma|$. Take the closure $\mathcal H$ in the product
of phase circles of the trajectory

$$
z_\gamma(s)=d_\gamma e^{is\gamma},\qquad s\in\mathbb R.
$$

Pair negative ordinates by conjugation.
The profile $Z_z(t)=\sum_\gamma z_\gamma e^{i\gamma t}$ is a continuous
function of $z$ with values in local $L^p$ for each finite $p\ge1$,
by §2 of the packet note. Translation preserves $\mathcal H$.

Every neighborhood in $\mathcal H$ of any of its points is visited
with positive lower logarithmic density, also on integer starts.
Indeed, restrict to a finite set of coordinates defining an open
cylinder around the point. Choose a rational basis $\beta_1,\dots,\beta_b$
for the span of those frequencies. Clear denominators so each
$\gamma$ is an integer combination of $\beta_j/D$ for one positive
integer $D$. The latter frequencies are rationally independent.
The character argument in §6 of the packet note gives equidistribution
of their phases, for $s=\log X$ under $dX/X$ or $s=\log n$ under
weights $1/n$. The selected coordinates are a continuous image of this
finite torus, including their fixed factors $d_\gamma$. Its image
is compact and contains the projection of $\mathcal H$. The preimage
of the cylinder is nonempty open, so has positive Haar measure.

Therefore the arithmetic lower limit for $a=\exp L$ is the minimum of

$$
\int_0^L e^{(1+p/2)t}|Z_z(t)|^pdt
$$

over $\mathcal H$, by the explicit formula and continuity as before.
The minimum vanishes precisely when there is a profile in the hull
that vanishes almost everywhere on $[0,L]$. This is a closed condition
in $(z,L)$ and is independent of the finite exponent. The attainable
lengths form a closed interval starting at zero; length $0.39$ is
excluded by [the uniform projection](../test-function-floors/proof.md)
even for the larger free-phase torus. This proves Theorem A.
When $a_{\rm ar}>1$ a common sequence of integer starts works for
all finite orders and ratios up to the endpoint, by approximating
one extremal profile coordinatewise. For each fixed order and
ratio in that regime every positive tolerance has positive lower
logarithmic visitation density.

The following observation will be crucial. For **any** rational-linear
map $\mathcal L:\operatorname{span}_{\mathbb Q}\Gamma\to\mathbb R$,
the point

$$
z_\gamma=d_\gamma e^{i\mathcal L(\gamma)}
\tag{5}
$$

belongs to $\mathcal H$. On each finite set this follows by the same
basis argument, choosing target phases
$e^{i\mathcal L(\beta_j)/D}$. Approximation on all finite sets
is membership in the product closure. A continuous choice of the
real values $\mathcal L(\beta)$ on a rational basis gives coordinatewise
continuous phases even if every nonbasis frequency depends on many
basis labels: each such expression is a **finite** rational combination.

## 3. Selecting the controls, then lifting their phases

Given prescribed nonnegative integer quotas $k_n\le N_n(d)$,
one can select $k_n$ labels from each indicated packet, with their
whole union rationally independent, if and only if
$r(\bigcup_{n\in J}P_n(d))\ge\sum_{n\in J} k_n$ for every finite $J$.

For clarity, this is the vector-space case of Rado's theorem.
For a finite list of packets create $k_n$ slots, each with its set of
choices $P_n(d)$. The hypothesis guarantees dimension at least
the number of slots for every subfamily, since partial use only lowers
the requested count. Induct on the number of slots. If a nonempty
proper subfamily is tight, solve it first; its independent representatives
span its entire union of choices. Pass to the quotient by that span
and apply induction to the rest, whose dimension condition follows by
adjoining the tight subfamily. If no proper nonempty subfamily is
tight, take any nonzero choice for the first slot and quotient by
that vector. Every remaining nonempty subfamily had at least one unit
of slack, so induction applies. The one-slot case is immediate.
For the infinite list pass to a diagonal subsequence of finite selections;
each packet has finitely many choices. Independence is tested on
finite sets. Necessity is immediate.

Denote the selected independent controls by $F$. Extend $F$ to a
rational basis for the full span (for example by greedily adjoining
the remaining labels in order whenever independent). We need not
assume that a control is independent of *all* the other ordinates.
The nonselected phases need not stay fixed when the selected ones move.

To implement the outward map of §3 of the packet note, use (5).
Set the real images of all additional basis elements to zero.
For each control at a positive packet use the desired unit phase

$$
\frac{\xi_\gamma+r_n u_n}{1+r_n\overline{u_n}\xi_\gamma}
=\xi_\gamma\frac{1+r_n u_n\overline{\xi_\gamma}}
 {\overline{1+r_n u_n\overline{\xi_\gamma}}}.
$$

A continuous **real** argument on the whole disk is
$\arg\xi_\gamma+2\arg(1+r_nu_n\overline{\xi_\gamma})$,
since the second argument is in the right half-plane for $r_n<1$.
For a positive control in the central packet use
$\arccos u_0$, continuous on the closed real interval.
Subtract a fixed argument of $d_\gamma$ to define
$\mathcal L(\gamma)$ for these basis labels. Formula (5) now supplies
every remaining phase consistently with all rational relations,
not by trying to divide an angle modulo $2\pi$ by a rational denominator.

Write $A_n$ for the total packet mass, $D_n$ for the nonselected mass,
$M_n$ for the largest single mass in a positive-index packet, and set
$C_n=A_n-2M_n$ for $n>0$. For the central packet use both signs for
$A_0,D_0$ and $C_0=A_0$. At an individual noncentral boundary, the
liminf of the radial component of the controlled sum as $r_n\uparrow1$
is at least $A_n-D_n-2M_n$, since all but at most one of the distinct
unit fractions align. The uncontrolled phases can reduce it by at most
another $D_n$, no matter how they vary. The central endpoint bound
is $A_0-2D_0$. Hence a strict uniform-in-parameters inequality

$$
\sum_m h_{n-m}B_m+2D_n<C_n
\tag{6}
$$

in every row suffices. Here $B_m$ uses **all** labels and their
absolute frequency offsets, as in the packet note.
Choose the disk radii individually with the remaining strict slack.
The finite Brouwer projections and compact limit of the packet note
then produce a gap **inside $\mathcal H$**. Row continuity holds
because each label phase is continuous and the error series converges
uniformly for each row. Fixing the unused parameters in finite-dimensional
Brouwer problems does not require the other phases to be fixed.

## 4. Explicit tolerances for width 30

Condition (1) supplies controls with at most $\lfloor N_n/q_n\rfloor$
uncontrolled labels in each packet. Use the same spacing $30$,
plateau radius $3/4$, kernel $h$ and weights as in the packet note.
For $0\le n<500$, that note bounded the first term on the left of
(6) by $0.55 C_n$. The central packet has just one positive label and
no loss. For the others the new integer check verifies

$$
2D_n\le 2\lfloor N_n/8\rfloor M_n<0.33 C_n
$$

using upward largest masses and downward capacities. It allows 1,808
uncontrolled labels out of the 16,163 positives in these 500 packets,
with the stated **individual** quotas; this is not a statement about
how many labels are actually dependent.

For $n\ge500$ sharpen one estimate from §5 of the packet note:
$B_m\le0.08 W_m$ for all $m$, where
$W_m=(1+\log(1+|m|))/(1+|m|)$. Check the first 32 nonnegative packets
using the smaller harmonic-sum numerator as before. For $m\ge32$
use $B_m\le(0.06\log m+0.13)/m$, $(m+1)/m\le33/32$ and
$\log m>3.4$. Thus the far-row term now has coefficient $0.48$
instead of $0.84$. In units of $C_n$ it is below $0.052$, and
the unchanged near term is at most $0.515(1.6+0.046)$.
Together they are below $0.9$.

Also, by the capacity lower bound (9) in the packet note,

$$
\frac{2M_n}{C_n}\le
\frac{2}{29.97(0.14\cdot6.2+0.11)}<0.069 .
$$

Since $A_n\ge N_n/(30n+16)$,

$$
\frac{2D_n}{C_n}\le
\frac{2}{25}\frac{30n+16}{30n-15}
\left(1+\frac{2M_n}{C_n}\right)<0.086.
$$

Thus (6) holds with room to spare in every row.
[verify_tolerances.py](verify_tolerances.py) rechecks the packet inputs,
the finite losses and these numerical margins using integer and rational
arithmetic. No calculation tests the rank condition (1).
The plateau has original length $1/20$, proving Theorem B.

## 5. Eventual majorities

We prove Theorem C. First increase $d$ by an odd integer factor
until $d\ge30$. Every new noncentral packet is the disjoint union
of old packets, and (2) still holds sufficiently far out.
For any fixed such width, the counting estimate in §5 of the packet
note gives, for $T=(n+1/2)d$,

$$
\left(\frac d{2\pi}-0.56+o(1)\right)\log T
\le N_n(d)\le
\left(\frac d{2\pi}+0.56+o(1)\right)\log T .
\tag{7}
$$

Thus the counts tend to infinity. Fix $\epsilon>0$ so small that
$1/2+4\epsilon<\rho$. In every sufficiently late packet use quota
$\lceil(1/2+4\epsilon)N_n(d)\rceil\le \rho N_n(d)$.
Select independent controls by §3. In any one late packet the
ratio of the smallest to largest mass tends to one as the index
grows. The controlled mass fraction is therefore eventually at least
$1/2+3\epsilon$ and $M_n/A_n\to0$.

Coarsen once more by a sufficiently large odd integer, to final
width $d'$, keeping the same independent controls. All new noncentral
packets consist entirely of good old packets, with largest mass at most
$\epsilon$ times the new packet mass. The positive part of the new
central packet has controlled mass fraction at least $1/2+2\epsilon$:
the initial exceptions have finite mass, whereas the total mass diverges
by (7). Reflection retains this fraction. Hence in the new notation

$$
C_n-2D_n\ge 2\epsilon A_n
$$

in every nonnegative row. The constants below may depend on the now
fixed width $d'$. By (7) and positivity in the initial packets,

$$
A_m\asymp W_m=\frac{1+\log(1+|m|)}{1+|m|},\qquad
B_m\le A_m/2,
$$

where the offsets are now $|\gamma/d'-m|$.

In the variable $x=d't$, take a trapezoid of plateau radius
$\delta\in(0,1/2)$ as in the packet note. Its derivative majorants
can be chosen with

$$
h_{\delta,j}\ll\min(\delta^2,(1+j^2)^{-1}),\qquad
\sum_j h_{\delta,j}\ll\delta.
$$

Indeed the absolute integral with weight $|x|$ gives $O(\delta^2)$,
and at $\delta |s|\ge 1$ the cosine formula of the packet note gives
$O(s^{-2})$ for the Fourier-transform derivative. Taking the supremum
over $|s-j|\le1/2$ only changes the absolute constant.

For indices $|m|\ge n/2$ the ratio $W_m/W_n\le2$. For the rest,
$n\ge1$, $|n-m|\ge n/2$ and the sum of these $W_m$ is
$O((1+\log(1+n))^2)$. Thus, uniformly for $n\ge0$,

$$
\frac{\sum_m h_{\delta,n-m}W_m}{W_n}
\ll \delta + (1+n)(1+\log(1+n))
\min(\delta^2,(1+n)^{-2})\ll\delta\log(e/\delta).
$$

Take $\delta$ sufficiently small, but fixed. The error in (6) is now
less than $\epsilon A_n$ in every row before adding $2D_n$.
The same construction gives a nonempty interval of vanishing of length
$2\delta/d'$, translated to start at zero. This proves the first part
of Theorem C.

To see that (3) suffices, bound its left side by $C\log T$ eventually.
Choose a fixed width $d\ge30$ with $d/(2\pi)-0.56>4C$. In any
nonempty finite union of sufficiently late packets, write $T$ for
the upper end of the last packet. That packet alone contains at least
$4C\log T$ labels by (7). The dimension of the relation space on
the union cannot exceed that on **all** labels through $T$, by extension
of a relation by zero. It is therefore at most one quarter of the
number of labels in the union. This is (2) with $\rho=3/4$. Taking
the contrapositive proves (4).

The distinction from individual self-sufficiency is real at the
level of linear algebra. For instance place 25 rationally independent
numbers close to each of a sequence of packet centers, keeping
independence across packets. In each packet append the sum of the
first 13 minus the sum of the remaining 12. Make the original offsets
small enough that this new number stays in the same packet. The
resulting abstract packets have joint rank 25 per 26 labels, yet every
number occurs in a relation. This illustrates the rank condition only;
these numbers are **not** zeta ordinates.

## 6. An elementary dyadic corollary and scope

For completeness, two statements about $M_{2,2}$, each taken separately,
are equivalent to RH using the [earlier crossing proof](../unique-two-fifths/proof.md):

1. There is exactly one real $X\ge 1$ with $M_{2,2}(X)=2/5$.
2. The largest integer $n\ge 1$ with $M_{2,2}(n)>2/5$ is 10.

The forward implications from RH are that proof. In the other direction
the finite certificate gives $M_{2,2}(10)>2/5>M_{2,2}(11)$ without RH.
If RH fails, Stechkin–Popov Theorem 7, (9.2), gives
$M_{1,2}(X)\to\infty$ as in [the projection note, §5](../test-function-floors/proof.md).
Cauchy–Schwarz gives $M_{2,2}(X)\ge M_{1,2}(X)^2$.
All sufficiently large integers then exceed the level and continuity
of the integral in its endpoints gives a second crossing beyond 11.
These equivalences do **not** prove RH.

### References

* R. Rado, [A theorem on independence relations](https://doi.org/10.1093/qmath/os-13.1.83),
  Q. J. Math. os-13 (1942), 83–89. The special selection argument was
  included in §3.
* G. Martin and N. Ng, [Inclusive prime number races](https://arxiv.org/abs/1710.00088),
  Definition 1.3 for comparison with self-sufficient ordinates.
* R. P. Brent, D. J. Platt and T. S. Trudgian,
  [The mean square of the error term in the prime number theorem](https://doi.org/10.1016/j.jnt.2021.09.016),
  [Corollary 1](https://maths-people.anu.edu.au/~brent/pd/rpb274-final.pdf).
* S. B. Stechkin and A. Yu. Popov,
  [The asymptotic distribution of prime numbers on the average](https://doi.org/10.1070/RM1996v051n06ABEH003000),
  [Russian original, printed p. 29](https://www.mathnet.ru/rus/rm1018),
  especially (8.2), its following comment, and Theorem 7, (9.2).

See also the references in the packet note for the explicit formula
and upstream zero audit. This is an analytic argument with a numerical
tolerance certificate, not a formalization, a priority claim, a rank
calculation on actual zeros or independent peer review.
