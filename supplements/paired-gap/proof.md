# A prescribed-amplitude gap of length $4\pi/87$

## 1. Result

In the notation of the [threshold note](../short-window-threshold/proof.md)
and the [rank note](../packet-rank/proof.md), the free gap length satisfies

$$
4\pi/87\le L_*<0.39.
$$

The new part is the **lower** bound. Consequently, assuming RH and LI,
the common critical ratio for
$X^{-1-p/2}\int_X^{aX}|\psi(x)-x|^pdx$, $1\le p<\infty$, is at least
$\exp(4\pi/87)$. This includes simultaneous convergence to zero
along one sequence of integer starts for all these exponents and
all $1<a\le\exp(4\pi/87)$. Section 6 gives a weaker sufficient rank
hypothesis in place of LI. Neither independence nor that weaker
hypothesis is established here.

Consider the real series

$$
Z_z(t)=\sum_{\gamma}z_\gamma e^{i\gamma t},\qquad
|z_\gamma|=w_\gamma=(1/4+\gamma^2)^{-1/2},\qquad
z_{-\gamma}=\overline{z_\gamma}
$$

over zeta ordinates, listed with multiplicity. First choose the positive
phases freely. The threshold note, §§2 and 6, proves local convergence
in all finite $L^p$, compactness, the upper bound by a first-zero
projection, and the arithmetic transfer under RH and LI. We need only
produce a free profile that vanishes almost everywhere on the specified
interval. We do this by changing the extension outside the interval and
matching offsets inside each frequency packet before taking magnitudes.

## 2. A periodic continuation

Set $x=29t$. Assign positive ordinates to packets
$29(m-\tfrac12)\le\gamma<29(m+\tfrac12)$, $m\ge0$, with
$\alpha=\gamma/29-m$. Reflect assignments for the negative ordinates.
Put $\tau=\pi/3$, $\delta=2\tau$. For $|\alpha|\le1/2$, use the following
continuous $2\pi$-periodic function:

$$
G_\alpha(x)=
\begin{cases}
 e^{i\alpha x}, & |x|\le\delta,\\
 1+2\cos(2\tau\alpha)-2\cos(\tau\alpha)e^{i\alpha u},
   & x=\pi+u\pmod{2\pi},\quad |u|\le\tau .
\end{cases}
$$

The two prescriptions agree at both endpoints. Write $d_j(\alpha)$
for its Fourier coefficients with basis $e^{ijx}$. A direct integration
gives real values

$$
d_0(\alpha)=\frac{1+2\cos(2\tau\alpha)}3,\qquad
d_j(\alpha)=d_0(\alpha)\frac{\alpha\sin(j\delta)}{\tau j(j-\alpha)}
\quad(j\ne0).
\tag{1}
$$

Indeed the two exponential terms for index $j$ have combined numerator
$\sin(2\tau(\alpha-j))-2(-1)^j\cos(\tau\alpha)\sin(\tau(\alpha-j))$
over $\pi(\alpha-j)$. This numerator is
$(-1)^j(1+2\cos(2\tau\alpha))\sin(j\tau)$, so adding the constant term
on the complementary arc gives (1); singular cases follow by continuity.

For $0\le s\le1/2$, $d_0(s)$ decreases from 1 to $2/3$, whereas
$s d_0(s)$ increases to $1/3$: the derivative is at least
$(2-\pi\sqrt3/3)/3>0$. Thus for $j\ne0$,

$$
d_j=0\quad(3\mid j),\qquad
|d_j|\le\frac{K}{3|j|(|j|-1/2)},\quad
K=0.827>\frac{3\sqrt3}{2\pi}.
\tag{2}
$$

Replace each term by $z_\gamma e^{imx}G_\alpha(x)$ and call the result
$V(x)$. The packet masses are $O(\log(2+|m|)/(1+|m|))$ by the count
in §4, hence square summable. By (2) each finite subsum has its sequence
of Fourier magnitudes bounded by the convolution of its packet masses
with a fixed summable kernel. Parseval and Young's inequality give
$L^2$ convergence uniformly in all phases. On the central arc this is
$Z_z(x/29)$ in $L^2$. Every Fourier coefficient
$V_n=\sum_m\sum_{\gamma\in I_m}z_\gamma d_{n-m}(\alpha)$
is continuous in the phases by absolute uniform convergence, where
$I_m$ denotes packet $m$.

## 3. Matching and outward control

In each packet $m\ge2$ sort the positive and negative offsets separately
in **decreasing absolute value**, then match corresponding ranks.
An unpaired offset stands alone, as does any zero offset. Use only
singletons in packet 1. Reflect groups for negative packets. All
members of a group $G$ have the same unit phase. Packet 0 contains
just the first positive ordinate and its negative, treated as two
singletons with conjugate phases. Put

$$
D_G=\sum_{\gamma\in G}w_\gamma d_0(\alpha),\qquad
C_n=\sum_{G\subset I_n}D_G-2\max_{G\subset I_n}D_G
\quad(n\ne0),\qquad C_0=\sum_{G\subset I_0}D_G.
$$

Define the maximum leakage charged to packet $m$ in row $n\ne m$ by

$$
L_{nm}=\sum_{G\subset I_m}
\left|\sum_{\gamma\in G} w_\gamma d_{n-m}(\alpha)\right|.
$$

We will verify
$C_n>\sum_{m\ne n}L_{nm}$, with spare capacity.
This implies that we can make every $V_n$ zero simultaneously:

* In packet 0 choose the positive unit phase $u_0+i\sqrt{1-u_0^2}$
  on $[-1,1]$. Its diagonal with the reflected term is $C_0u_0$.
* Give each packet $n>0$ a closed unit disk parameter $u_n$,
  distinct unit constants $\xi_G$ and a radius $r_n<1$. Give group
  $G$ phase $(\xi_G+r_n u_n)/(1+r_n\overline{u_n}\xi_G)$.
  As $r_n\uparrow1$, the liminf of the least radial component of
  its packet diagonal on $|u_n|=1$ is at least $C_n$. Indeed along
  any convergent sequence of boundary points approaching $\zeta$,
  all fractions tend to $\zeta$ except possibly the one with
  $\xi_G=-\zeta$; that one can cost at most $2D_G$.
* Choose each radius close enough to 1 to dominate the leakage in
  its own row. On every individual boundary
  $\Re(\overline{u_n}V_n)>0$. For any finite initial set of parameters,
  fix the others and apply Brouwer to the coordinatewise projections
  of $u_n-V_n$ onto their disks or interval. No fixed point can have
  a boundary coordinate by the strict sign; an interior fixed point
  forces those $V_n$ to vanish. Pass to a diagonal subsequence in
  the compact product. Continuity gives all rows zero, including the
  negative rows by reflection.

It follows that $V=0$ almost everywhere, yielding the gap of length
$2\delta/29=4\pi/87$. The argument proving the signs follows next.

## 4. Infinite rows

By [Brent–Platt–Trudgian, Corollary 1](https://maths-people.anu.edu.au/~brent/pd/rpb274-final.pdf),

$$
N(v)=\frac v{2\pi}\left(\log\frac v{2\pi}-1\right)+\frac78+Q(v),
\qquad |Q(v)|\le0.28\log v\quad(v\ge2\pi).
$$

Both one-sided limits obey the bound. In packet $m\ge250$ the main
term against any nonnegative weight $f(\alpha)$ of bounded variation is

$$
B\int_{-1/2}^{1/2} f(s)\log(B(m+s))\,ds,\qquad
4.615<B=29/(2\pi)<4.616 .
$$

The absolute error is bounded by $0.28\log(29m+14.5)$ times the
endpoint heights plus total variation, by partial summation. Here and
below the displayed decimal majorants can be checked as rationals by
[verify.py](verify.py), function *elementary_bounds*.

Write $N_m$ for the number of labels and $R_m$ for the supremum
over $0<y\le1/2$ of the absolute difference in counts of
$\alpha\ge y$ and $\alpha\le-y$. Then

$$
N_m\le5.176\log m+8.97,\qquad
R_m\le1.12(\log m+3.37)+0.005.
\tag{3}
$$

For the second inequality there are four endpoints, and the main
term difference is at most
$B\int_0^{1/2}\log((m+s)/(m-s))\,ds\le B/(4(m-1/2))$.

Write $J_i=\int_{-1/2}^{1/2}s^i d_0(s)\,ds$. By integrating alternating
Taylor bounds, $J_0>0.8846$ and $J_2<0.06622$. Endpoint heights plus
variation equal 2 for $d_0$ and $2/3$ for $s^2d_0$. Use
$1/(29m+15)\le w_\gamma\le1/(29(m-1/2))$. Each group has at most two
labels, so for $n\ge500$,

$$
\begin{aligned}
29n C_n&\ge 0.9989\left[
  0.8846\cdot4.615(\log n+1.528)-0.56(\log n+3.369)\right]-4.005\\
&>3.518\log n+0.341.
\end{aligned}
\tag{4}
$$

To bound leakage from $m\ge250$, put $j=n-m$ with $3\nmid j$.
In (1) use

$$
\frac{\alpha}{1-\alpha/j}
=\frac{\alpha+\alpha^2/j}{1-\alpha^2/j^2}.
$$

For the odd part, $f(s)=s d_0(s)/(1-s^2/j^2)$ increases on $[0,1/2]$.
Temporarily give every member the weight $1/(29m)$. The sum over
groups of the absolute differences of the two $f$ values in a pair
(padding with zeros) is at most $R_m f(1/2)$. Indeed, write each
difference as the integral of the difference of threshold indicators
against $df$. At each threshold the two sorted lists give initial
segments of ranks, so the sum of absolute indicator differences is
exactly the absolute count imbalance. Restoring the true weights
costs at most $(0.53 N_m/m)f(1/2)$ in these scaled units, since
$|29m w_\gamma-1|\le0.53/m$.

For the even part use
$V'_m=\sum_{\gamma\in I_m}w_\gamma\alpha^2d_0(\alpha)$ and bound the
denominator at $1/2$. Reflecting as needed, we obtain

$$
L_{nm}\le\frac K{j^2-1/4}\left(U_{|m|}+\frac{V'_{|m|}}{|j|}\right),
\qquad 29m U_m=\frac{R_m+0.53N_m/m}3.
\tag{5}
$$

By (3) and the moment estimates,

$$
\begin{aligned}
U_m &\le u(m)=\frac{0.3771\log m+1.267}{29m},\\
29m V'_m &\le1.0021\left[0.06622\cdot4.616(\log m+1.533)
                +(0.56/3)(\log m+3.37)\right],\\
V'_m &\le v(m)=\frac{0.4934\log m+1.101}{29m}.
\end{aligned}
$$

### Summing the bounds

The sums over $3\nmid j$ of $K/(j^2-1/4)$ and
$K/(|j|(j^2-1/4))$ are respectively below 3.001 and 2.481.
Sum through 1024 and telescope the first denominator in the tails.

For $n\ge500$, first take $|m|\ge n/2$. The functions $u,v$ are
decreasing in this range. For $|m|\ge n$ use their values at $n$.
For $n/2\le m<n$ multiply those values by at most
$n/m\le1+2j/n$. For $-n<m\le-n/2$ use a factor 2, noting $j\ge1.5n$.
Therefore this part of the leakage is at most

$$
3.029 u(n)+2.488 v(n).
\tag{6}
$$

Indeed the extra costs above the two kernel sums are bounded by

$$
\frac{2K(1.5+\log n)}n+\frac{K}{1.5n-1},
\qquad
\frac{3.001}n+\frac{K}{(1.5n-1)^2}
$$

respectively, decreasing from $n=500$. Use
$\sum_{j=1}^n j/(j^2-1/4)\le 1.5+\log n$:
the first term is $4/3$, and for $j\ge2$ bound the excess over $1/j$
by $1/(3j^3)$ and compare the sum with the integral from 1.

For $|m|<n/2$ all labels have $|\gamma|\le15n$ and $j>n/2$.
By partial summation for $T\ge2\pi$,

$$
\sum_{0<\gamma\le T} w_\gamma
\le\sum_{0<\gamma\le T}1/\gamma
\le\frac{\log^2(T/(2\pi))}{4\pi}+\frac14.
$$

Indeed $N(2\pi)=0$, $Q(2\pi)=1/8$; the upper endpoint plus integral
errors are at most
$0.28(1+\log(2\pi))/(2\pi)<1/4$ after cancellation at $T$.
By (2) the far leakage, multiplied by $29n$, is bounded by

$$
\frac{33}{n-1}\left[0.160(\log n+0.88)^2+0.5\right]<0.57.
\tag{7}
$$

This decreases from 500. Equations (4), (6), (7) give the margin

$$
29n\left(C_n-\sum_{m\ne n}L_{nm}\right)>
0.31+1.14(\log n-6.2) \qquad (n\ge500).
\tag{8}
$$

Here the lower affine bound before rounding is
$(3.518\log n+0.341)-3.029(0.3771\log n+1.267)
-2.488(0.4934\log n+1.101)-0.57$.

## 5. Finite rows

For $0\le n<500$, [verify.py](verify.py) uses the earlier
[checked rational zero brackets](../unique-two-fifths/certificate.py)
for positive packets $0,\ldots,689$, i.e. 22,486 positive labels below
$19995.5$. The upstream Hardy-Z and counting audit is a prerequisite;
hashes only identify the inputs. No bracket crosses a packet boundary
or an offset sign change. Within each sign, the sorted order follows
from disjointness. The checker bounds the weights by integer square
roots and $d_0$ by degree 14 and 16 alternating cosine bounds,
rounding outwards at scale $10^{18}$.

For $0<|j|\le24$, $3\nmid j$, it bounds the signed sums of
$w_\gamma d_0(\alpha)\alpha/(j-\alpha)$ inside each group by
endpoint intervals, *then* charges the absolute value times $K/|j|$.
This is valid because $\alpha/(j-\alpha)$ is increasing for $j>0$
and decreasing for $j<0$. For larger separations use (2) term by
term. For omitted $|m|\ge690$, use (3) and monotonicity to get
$N_{|m|}/(87(|m|-1/2))<0.00073$. Here $|j|\ge191$, so (2) gives
total omitted leakage below
$2K\cdot0.00073/190<0.000007$ by telescoping a majorant
$1/(|j|(|j|-1))$.

All 500 ratios of charged leakage to lower capacity are below 0.80
for free phases (largest upper bound $0.796358468411$). Reflection
covers the negative rows. Together with (8) this completes the free
construction. Equation (2) of the threshold note now holds with the
improved lower endpoint, **assuming RH and LI**.

## 6. An explicit allowance for linked phases

Still assume RH. Instead of LI, suppose that every finite union
of positive packets (using only the positive label in packet 0)
has rational rank at least the sum of its per-packet quotas
$N_m-e_m$, where

$$
e_m=
\begin{cases}
0 & m=0,\\
\lfloor N_m/13\rfloor & 1\le m<250,\\
\max(0,\lfloor(\log m-6)/5\rfloor)& m\ge250.
\end{cases}
$$

Here $N_0=1$ for this rank condition. Then the **arithmetic**
threshold $a_{\rm ar}$ of the rank note is at least $\exp(4\pi/87)$.
These explicit quotas are a sufficient condition only; in particular
the jump down at 250 is an artifact of changing estimates.

By §§2–3 of the rank note, select jointly independent labels meeting
these quotas, extend them to a rational basis and lift the desired
unit phases continuously to real arguments on each control disk or
interval, compensating the fixed arithmetic phases. Apply the resulting
rational-linear functional to all labels, putting zero on extra basis
elements. Every resulting phase point lies in the arithmetic hull.
For the controls use exactly the model phases of §3 above, **including
a common model phase for matched labels**. Uncontrolled labels need not
follow the model; they can depend on all the controls. Each costs at
most twice its weighted coefficient magnitude relative to the model.

For $n<500$ the verifier adds $2e_n$ times the largest weight for the
diagonal, and for $0<|j|\le24$, $3\nmid j$, adds the largest weight of
packet $m$ times $e_{|m|}K/(j^2-1/4)$, since $2|d_j|\le K/(j^2-1/4)$
by (2). For larger separations we already charged phases individually;
there is no extra cost. The largest augmented ratio is at most
$0.880983301431$. The finite allowances sum to 442; they specify
packet-by-packet quotas, **not** a measured rank deficit.

For $n\ge500$, again (7) needs no adjustment. In the near range
$|m|\ge n/2$ we have $|m|\ge250$. Put $g(n)=(\log n-6)/(5n)$.
Whenever $e_{|m|}>0$ we have $|m|\ge e^{11}>32768$. For $|m|\ge n$
we have $e_{|m|}/|m|\le g(n)$: $g$ decreases after $e^7$, and on
$[500,e^7]$ we have $g(n)\ge g(500)>g(e^{11})$.
For $n/2\le |m|<n$ multiply $g(n)$ by at most $n/|m|$.
Sum as in (6) with the first kernel, including the diagonal separately.
The extra charge after multiplying by $29n$ is at most

$$
1.0021(2+3.029)n g(n)<1.009(\log n-6).
$$

Subtracting from (8) leaves more than $0.108$. Thus the outward
argument still works. Each coordinate phase depends continuously
on the product of controls (a rational combination uses finitely many
basis elements). Hence the finite Brouwer and compactness argument
is valid even though uncontrolled labels are not independent. The
arithmetic-hull transfer in the rank note proves the assertion.

This is a conditional analytic argument and an integer inequality
certificate. It is not a proof of RH, LI, or any actual rank quota,
nor a formalization, independent review or claim of priority.
