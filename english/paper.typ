#set document(title: "A band-limited upper bound for the dyadic mean square in the prime number theorem", description: "An explicit consequence of the Riemann theorem, with reproducible interval and integer certificates.")
#let ink=rgb("#202a32")
#let tone=rgb("#105e60")
#let soft=rgb("#52636b")
#set page(paper: "a4", margin: (x: 24mm, top: 24mm, bottom: 23mm), header: context if counter(page).get().first()>1 {text(size: 8.2pt, fill: soft)[Dyadic mean square in the prime number theorem #h(1fr) Research manuscript]}, footer: context align(right,text(size: 8.5pt,fill:soft,counter(page).display())))
#set text(font: "Libertinus Serif", size: 12pt, lang: "en", fill: ink)
#set par(justify:true, leading:0.75em, spacing:0.68em)
#set heading(numbering:"1.")
#show heading.where(level:1): set text(size:16pt, weight:"bold")
#show heading.where(level:1): set block(above:0.9em,below:0.7em)
#let sub(s)=block(sticky:true,above:.8em,below:.25em,text(weight:"bold",fill:tone,s))
#set math.equation(numbering:"(1)")
#show math.equation.where(block:true): set block(above:0.53em,below:0.53em)
#let sinc=math.op("sinc")
#let tr=math.op("tr")
#let dd=math.dif
#let report(title,body)=block(width:100%,inset:(x:9pt,y:7pt),fill:rgb("#eff5f4"),stroke:(left:1.4pt+tone),[#text(weight:"bold",fill:tone)[#title] #body])
#text(size:8.5pt,fill:soft)[ENGLISH RESEARCH MANUSCRIPT #h(1fr) 22 November 2026]
#v(4mm)
#text(size:22pt,weight:"bold")[A band-limited upper bound for the dyadic mean square in the prime number theorem]
#v(2.5mm)
#text(weight:"bold",fill:tone)[Abstract.] Using the Riemann theorem on the real parts of zeta zeros, we prove that the upper limit of $X^(-2) integral_X^(2X) (psi(x)-x)^2 dd x$ is less than $0.441968$. A translated squared sinc majorizes the integral weight in logarithmic coordinates. Its Fourier transform restricts the resulting double sum to zero ordinates less than six units apart. Interval computations cover all 22,491 positive ordinates below 20,000. An explicit one-sided counting argument bounds the remaining pairs, including those straddling the cutoff. A separate trace estimate for a finite Gram matrix gives the weaker bound $0.712751$.

= Statement and normalization
Let $psi(x)=sum_(p^k<=x) log p$, where $p$ runs over the primes and $k>=1$. Write
$ M(X)=1/X^2 integral_X^(2X) (psi(x)-x)^2 dd x quad (X>1). $ <mean>

Here the _Riemann theorem_ states that every nontrivial zero of the Riemann zeta function has real part $1/2$. Alpöge released a formal proof on 20 November 2026 [5]. The Lean and Mathlib communities confirmed the statement and the proof the following day [6,7].

#report[Theorem 1.][$limsup_(X->infinity) M(X) < 0.441968$.]

Brent, Platt and Trudgian obtained $0.8603$ from the same critical-line property. Their Remark 2 bounds the dominating absolute sum $B$ by $0.8599$ [1]. They also proved that $M(X)$ has no finite limit. Conversely, by Stechkin and Popov [1, §4], a finite upper limit in the extended reals forces every nontrivial zero onto the critical line. Our proof allows multiple zeros and rational relations among their ordinates.

#sub[The explicit formula on a fixed interval]
Put $ell=log 2$, $x=X e^t$ and $H=X^(3/4)$. By the Riemann theorem we may write each nontrivial zero as $rho=1/2+i gamma$. All zero sums use multiplicity. With $a_gamma=1/abs(rho)$, set
$ c_gamma=X^(i gamma)/rho, quad S_H(t)=sum_(abs(gamma)<=H) c_gamma e^(i gamma t). $
The truncated explicit formula in [1, §5.2], from [2, Theorem 12.5], has error $O(x log^2 x/H)$ for large $x>=H$. Since $X<=x<=2X$, division by $sqrt(X)$ makes the error $O(X^(-1/4) log^2 X)$ uniformly. The value assigned at a jump of $psi$ has no effect on @mean. Partial summation of the zero count gives $sum_(abs(gamma)<=H) a_gamma=O(log^2 H)$. Squaring the formula and using $dd x=X e^t dd t$ therefore gives
$ M(X)=integral_0^ell e^(2t) abs(S_H(t))^2 dd t + O(X^(-1/4) log^4 X). $ <explicit>

#pagebreak()
= A majorant with compact Fourier support
Write $sinc(y)=sin(y)/y$, with $sinc(0)=1$, and set
$ b=3, quad c=19/30, quad C=81/20, quad R=2b=6, quad
  W(t)=C sinc^2(b(t-c)). $
We claim that $W(t)>=e^(2t)$ on $[0,ell]$. Set $y=b(t-c)$. The whole interval lies in $abs(y)<pi$. For $y!=0$,
$ frac(dd^2,dd t^2) log frac(e^(2t),sinc^2(y))=
 2b^2(1/(sin^2 y)-1/y^2)>=0. $ <convex>
The inequality follows from $abs(sin y)<=abs(y)$. The power series of $sin y$ gives $1/(sin^2 y)-1/y^2=1/3+O(y^2)$, so the second derivative extends to $2b^2/3$ at $t=c$. Convexity bounds the log ratio by its larger endpoint value. Outward-rounded checks of the ratios themselves give bounds $4.031341$ at $0$ and $4.043211$ at $ell$, both less than $C$. Outside the interval $W>=0$.

#figure(image("window.svg",width:93%,alt:"On the left the sinc-squared majorant covers the exponential on the integration interval. On the right its normalized Fourier magnitude is a triangle."),caption:[The majorant in log coordinates and the normalized modulus of its Fourier transform.])

We use $hat(W)(v)=integral_(-infinity)^infinity W(t)e^(i v t) dd t$. The representation $sinc(b t)=(2b)^(-1) integral_(-b)^b e^(i s t) dd s$ and convolution of the two interval indicators give
$ hat(W)(v)=D e^(i c v) (1-abs(v)/R)_+, quad D=C pi/b=27pi/20, $ <fourier>
where $u_+=max(0,u)$. For instance, the convolution at $v$ is the overlap length $(2b-abs(v))_+$. Fourier inversion contributes the factor $2pi$. The translated window is integrable, so finite exponential sums may be integrated term by term. Majorize @explicit by the integral over the real line and take absolute values _after_ applying @fourier. This yields
$ limsup_(X->infinity) M(X) <= D P_infinity, quad
 P_infinity=sum_(gamma,eta) a_gamma a_eta (1-abs(gamma-eta)/R)_+. $ <global>
For each finite $H$ the corresponding sum is bounded by the same nonnegative series. The next section proves convergence. No interchange of an infinite zero sum with an integral is required.

#pagebreak()
= A tail bound that includes cross-cutoff pairs
Let $P_T$ be the restriction of $P_infinity$ to $abs(gamma), abs(eta)<=T$. The first positive ordinate exceeds 14, so every opposite-sign pair has zero triangular weight. For $N(v)=#math.op("card"){ gamma : 0<gamma<=v }$, counted with multiplicity, [1, Corollary 1] gives
$ abs(N(v)-F(v))<=A log v, quad A=0.28, quad
 F(v)=v/(2pi)(log(v/(2pi))-1)+7/8 quad (v>=2pi). $
We use the right-continuous count. At a jump the same estimate follows from right limits if a boundary convention is used in stating the count.

Fix $v>T>=100$ and $0<=r<=R$. We have $v-r>=T-R>=94>2pi$. The derivative $F'(v)=log(v/(2pi))/(2pi)$ is increasing, hence
$ N(v)-N(v-r)<= r/(2pi) log(v/(2pi)) + 2A log v. $ <local>
Averaging over $0<=r<=R$ counts an ordinate $u$ with weight $(1-(v-u)/R)_+$ for $u<=v$. In particular, every occurrence at $u=v$ contributes one, while an ordinate at $u=v-R$ contributes zero. With $h_1=R/(4pi)+2A$ and $h_0=2A log(2pi)$ we obtain
$ sum_(v-R<u<=v) (1-(v-u)/R)<=h_1 log(v/(2pi))+h_0. $ <one>

For a pair in $P_infinity-P_T$ with positive ordinates, choose its larger ordinate $v$. Then $v>T$ even if the smaller ordinate $u$ is at or below $T$. If the weight is positive, $u>v-R$, whence
$ a_u a_v <= 1/(v(v-R)) <= frac(1,(1-R/T)v^2). $
Two signs and two orders cost a factor of at most four. Equal-ordinate pairs may be counted twice in this majorization, which preserves the upper bound even at a multiple zero. For $L=log T$, [1, Lemmas 5–6] give
$ sum_(v>T) 1/v^2 <= L/(2pi T), quad
 sum_(v>T) log(v/(2pi))/v^2 <= (L^2-L)/(2pi T). $
The present cutoff satisfies the required bounds $T>=2pi e$ and $T>=4pi e$, respectively. Inserting @one proves
$ 0<=P_infinity-P_T<=E(T):=frac(4(h_1(L^2-L)+h_0 L),(1-R/T)2pi T). $ <tail>
More formally, the argument first bounds every finite outer cutoff, uniformly in that cutoff. Monotone convergence of nonnegative sums gives both convergence and @tail. In particular it also controls the two mixed rectangles cut by $T$. For numerical evaluation a useful cancellation is
$ D E(T)=frac(27,10(T-6))[(3/(2pi)+14/25)(L^2-L)+14/25 log(2pi)L]. $ <simplified>

#pagebreak()
= The finite calculation
Let $0<gamma_1<dots<gamma_n<=T$ be the simple zeros isolated below the cutoff and put $a_j=(1/4+gamma_j^2)^(-1/2)$. Reflection and ordering give the exact identity
$ P_T=2 sum_j a_j^2 +4 sum_(j<k, gamma_k-gamma_j<R)
 a_j a_k (1-(gamma_k-gamma_j)/R). $ <finite>
Simplicity in this finite range is certified below. It is not assumed for the tail. At $T=20000$, FLINT's ordinate isolation and counting routines [3,4] give $n=22491$. The last included ordinate lies in $(19999.2756,19999.2757)$ and the next ordinal lies in $(20000.1281,20000.1282)$. There are $143273$ distinct unordered positive off-diagonal pairs in the band.

#figure(table(columns:(1fr,1fr,1.15fr,1.15fr,1.55fr),align:right,stroke:none,inset:(x:5pt,y:4pt),
 table.hline(stroke:.7pt),table.header([$T$],[$N(T)$],[$D P_T$],[$D E(T)$],[$D(P_T+E(T))$]),table.hline(stroke:.4pt),
 [1,000],[649],[0.384344],[0.134315],[0.518659],
 [5,000],[4,520],[0.418059],[0.040652],[0.458711],
 [10,000],[10,142],[0.424408],[0.023757],[0.448164],
 [20,000],[22,491],[0.428239],[0.013730],[0.441968],table.hline(stroke:.7pt)),
 caption:[Upper endpoints rounded upwards in each column separately. The tail column bounds the omitted contribution.],kind:table)

Directed Arb enclosures and comparisons with exact rationals give
$ D P_(20000)<0.428238013, quad D E(20000)<0.013729818. $ <caps>
Equations @global, @tail and @caps give $limsup M(X)<0.441967831<0.441968$, proving Theorem 1. The directly evaluated upper expression is enclosed in $0.4419678300739930265638 plus.minus 4.47 times 10^(-23)$. This interval encloses the computed majorant only.

#sub[Rechecking the zeros]
The second program forms disjoint rational brackets of width $3 times 10^(-10)$ using only approximate centers as hints. It verifies signs of the real-valued Hardy function $Z(t)=exp(i theta(t)) zeta(1/2+i t)$ at both endpoints using direct evaluations of $zeta$ and $log Gamma$. Here $theta(t)=op("Im")log Gamma(1/4+i t/2)-(t/2)log pi$. There are $22491$ sign changes strictly below $T$, matching the certified count with multiplicity. Each bracket therefore contains exactly one zero, and these brackets exhaust the count. The additional sign change above $T$ confirms a zero there. Its status as the next ordinal comes from the primary isolation routine. Recomputing @finite on the rational brackets in a different traversal encloses the total upper expression in $(0.4419678299,0.4419678303)$. Both analytic numerical checks use the same Arb kernel. The integer certificate in Section 5 gives a separate check of the entire finite sum.

#pagebreak()
= An integer certificate for the finite sum
Use integer scales $Q=10^10$, $S=10^17$ and $B_0=6Q$. For the $j$th bracket write $l_j <= Q gamma_j <= l_j+3$. Choose an integer $w_j$ satisfying
$ w_j^2(4l_j^2+Q^2)>=4S^2 Q^2. $ <wcert>
Since $l_j>=0$, this implies $S a_j<=w_j$. For $j<k$ the triangular factor is bounded by $(B_0+l_j+3-l_k)_+/B_0$. Consequently $P_T<=U/(B_0S^2)$, where
$ U=2B_0 sum_j w_j^2+
    4 sum_(j<k) w_j w_k (B_0+l_j+3-l_k)_+ . $ <integer>
The value of $U$ for the published brackets is
#align(center, text(size:10.6pt,font:"Libertinus Serif")[60583285803317646784955235382423270618469768.])
The total is an integer. Every bracket is used, including ones that have no neighbor in the band. Once $B_0+l_j+3<=l_k$, row $j$ contributes zero to row $k$ and every later row. The Lean code checks the equivalence between this pruning rule and the unrestricted pair sum. Using $27pi/20 < 4.2411500824$ recovers the first inequality in @caps. The check leaves the mathematical identification and completeness of the input zero brackets to the isolation and counting argument of the preceding section.

= A second bound from a finite Gram matrix
For the original weight put
$ K(v)=integral_1^2 u^(1+i v) dd u=frac(4 e^(i v log 2)-1,2+i v), quad
 B=sum_(gamma,eta)a_gamma a_eta abs(K(gamma-eta)). $ <gram>
The absolute series satisfies $B<=0.8599$ [1, (4), Corollary 2 and Remark 2]. In the finite expansion @explicit, retain the square block $S_0 times S_0$ for the first 100 positive ordinates and their negatives. For large $X$ this block is present. If $B_0'$ is its contribution to the absolute sum and $U_0$ bounds the block as a quadratic form, then
$ limsup_(X->infinity) M(X)<=B-B_0'+U_0. $ <replace>
Indeed the terms outside the block have modulus sum at most $B-B_0'$. The interval evaluation subtracts a lower endpoint of $B_0'$ when constructing an upper bound.

Let $K_0=(K(gamma_j-gamma_k))_(j,k)$, $v_j=overline(c_(gamma_j))$, $D_0=op("diag")(a_j^(3/10))$ and $A_0=D_0 K_0 D_0$. The integral representation makes $K_0$ and $A_0$ Hermitian positive semidefinite. The block equals $v^ast K_0 v$. Applying the Rayleigh quotient to $D_0^(-1)v$ gives
$ v^ast K_0 v<= (tr(A_0^512))^(1/512) sum_j a_j^(7/5)=:U_0. $
Nine successive squarings enclose the trace. Outward enclosures give $B_0' in (0.424786506449,0.424786506451)$ and $U_0 in (0.277637473437,0.277637473439)$. Substitution into @replace gives $limsup M(X)<0.712751$. Using the printed corollary's $0.8603$ alone gives $<0.713151$.

#pagebreak()
= Scope and reproduction
Theorem 1 gives an asymptotic upper bound as a consequence of the Riemann theorem. An explicit starting value of $X$ remains to be determined. No matching lower bound for the upper limit or optimality claim for this choice of window is asserted. The comparison uses the same integral and normalization as [1]. Their Section 4 also uses a power of sinc to study a lower bound. Here the translated square majorizes the weight for an upper bound. The tail uses the zero-counting bound already certified in [1, Corollary 1], whose numerical verification extends far beyond the cutoff used in this paper.

The original calculation used exact rational inputs and 144-bit ball arithmetic. This revision repeated the indexed computation at 160 bits and the sign-change and Gram computations at 192 bits. The enclosed result for the sign-change route is limited chiefly by the fixed bracket width. The original replication files, the reviewed English source, and the Lean project specify their exact environments.

#sub[Reproduction]
With Python 3.12 and #raw("python-flint==0.9.0") (FLINT 3.6.0), the three commands below regenerate the window bound, the bracket check and the Gram bound. The first program regenerates ordinates by index. The second uses the centers as hints, verifies the signs and total count, and re-evaluates the finite sum.
#block(fill:rgb("#f1f4f4"),inset:9pt,width:100%,text(size:8.8pt)[#raw("python verify_window.py --height 20000 --bits 144\npython audit_brackets.py zeros-20000.tsv --bits 192\npython verify_gram.py --bits 192",block:true)])

Lean 4.24.0 with mathlib v4.24.0 verifies the window inequality on the whole interval, the finite double sum, the counting argument from its stated estimates, and the numerical tail cap. It also checks the finite Fourier expansion from the scalar transform identity. The project takes the Riemann theorem as a proof argument. Its external formal proof was checked with Lean 4.33.1 [6,7]. An end-to-end formalization of our bound still requires connecting that proof and supplying four local inputs, namely the integrated explicit formula, the window transform, identification of the bracketed zeros, and the zero-count and tail-moment estimates. The project README gives their exact types.

#sub[References]
[1] R. P. Brent, D. J. Platt and T. S. Trudgian. The mean square of the error term in the prime number theorem. _Journal of Number Theory_ *238* (2022), 740–762. #link("https://doi.org/10.1016/j.jnt.2021.09.016")[doi:10.1016/j.jnt.2021.09.016].

[2] H. L. Montgomery and R. C. Vaughan. _Multiplicative Number Theory I. Classical Theory_. Cambridge University Press, 2006. Theorem 12.5. #link("https://doi.org/10.1017/CBO9780511618314.014")[Chapter DOI].

[3] F. Johansson. Arb: efficient arbitrary-precision midpoint-radius interval arithmetic. _IEEE Transactions on Computers_ *66* (2017), 1281–1292. #link("https://doi.org/10.1109/TC.2017.2690633")[doi:10.1109/TC.2017.2690633].

[4] The FLINT Development Team. Zeros of the Riemann zeta function. _FLINT documentation_. #link("https://flintlib.org/doc/acb_dirichlet/zeta-zeros.html")[Zero isolation and counting]. #link("https://python-flint.readthedocs.io/en/stable/acb.html")[Python interface].

[5] L. Alpöge. Announcement of the formal proof, 20 November 2026. #link("https://alpo.ge/remark.pdf")[Author’s note].

[6] Lean and Mathlib communities. Joint statement on the verification of the theorem and proof, 21 November 2026. #link("https://leanprover-community.github.io/blog/posts/riemann-hypothesis/")[Community statement].

[7] A. V. Sutherland. Verification files and independent kernel checks, 21 November 2026. #link("https://math.mit.edu/~drew/grh/")[MIT verification record].
