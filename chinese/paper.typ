#let ink = rgb("#212c31")
#let accent = rgb("#115f62")
#let muted = rgb("#526069")
#let cjk = sys.inputs.at("cjk", default: "SimSun")
#let sans = sys.inputs.at("heading", default: "Noto Sans SC")
#let headfont = sans
#set document(title: "黎曼定理与素数定理误差的二倍区间均方上界", description: "由黎曼定理推出的显式渐近上界及其计算证书")
#set page(paper: "a4", margin: (x: 23mm, top: 23mm, bottom: 23mm),
  header: context if counter(page).get().first() > 1 {
    text(size: 8.2pt, fill: muted)[素数定理误差的二倍区间均方 #h(1fr) 解析数论]
  },
  footer: context align(right, text(size: 8.6pt, fill: muted, counter(page).display("1"))))
#set text(font: ("Libertinus Serif", cjk), lang: "zh", size: 11.8pt, fill: ink)
#set par(justify: true, leading: 0.62em, spacing: 0.62em)
#set heading(numbering: "1.")
#show heading.where(level: 1): set text(font: headfont, size: 16pt, weight: "bold", fill: ink)
#show heading.where(level: 1): set block(above: 0.85em, below: 0.85em)
#set math.equation(numbering: "(1)", supplement: [式])
#show math.equation.where(block: true): set block(above: 0.68em, below: 0.68em)
#let name(s) = text(font: headfont, weight: "bold", fill: accent, s)
#let sub(s) = block(sticky: true, above: 0.85em, below: 0.32em, name(s))
#let theorem(s, body) = block(width: 100%, fill: rgb("#f0f5f4"), inset: (x: 11pt, y: 8pt),
  stroke: (left: 1.7pt + accent), [#name(s) #h(0.45em) #body])
#let sinc = math.op("sinc")
#let tr = math.op("tr")
#let tail = math.op("Tail")
#let dd = math.dif

#text(font: headfont, size: 9pt, fill: muted)[中文修订稿 #h(1fr) 2026 年 11 月 22 日]
#v(4mm)
#text(font: headfont, size: 22pt, weight: "bold")[黎曼定理与素数定理误差的\ 二倍区间均方上界]
#v(1.5mm)
#text(size: 12.1pt, style: "italic", fill: muted)[A band-limited upper bound for the dyadic mean square in the prime number theorem]
#v(4mm)

#name[摘要]　设 $psi$ 为第二切比雪夫函数。由黎曼定理关于零点实部的结论，本文证明 $X^(-2) integral_X^(2X) (psi(x)-x)^2 dd x$ 的上极限小于 $0.441968$。证明在对数坐标上用平方 sinc 函数控制原积分的权重，使估计中只保留纵坐标之差小于 6 的零点对。高度 20,000 以内的和用区间算术核验，其余全部零点用显式计数不等式处理。另一个只用前 100 对共轭零点的有限矩阵证明给出 $0.712751$。两种方法都允许高处零点有重数。

#name[关键词]　黎曼定理　素数定理　均方误差　傅里叶变换　区间算术

= 问题与结论

设 $p$ 遍历素数，$k$ 遍历正整数。对 $X>1$ 定义
$ psi(x)=sum_(p^k <= x) log p, quad M(X)=frac(1,X^2) integral_X^(2X) (psi(x)-x)^2 dd x. $ <def-m>
素数定理给出 $psi(x) ∼ x$。这里的 $M(X)$ 刻画误差在从 $X$ 到 $2X$ 的整段区间内累积的平方大小。本文所称“黎曼定理”指 $zeta(s)$ 的每个非平凡零点实部均为 $1/2$。Alpöge 于 2026 年 11 月 20 日公开形式化证明［5］，Lean 与 Mathlib 社区于次日确认了定理陈述和证明［6，7］。

#theorem[定理 1][#math.equation(block: true, numbering: none, $limsup_(X -> infinity) M(X) < 0.441968.$)]

Brent、Platt 与 Trudgian 从同一零点性质导出 $0.8603$，并将控制该积分的绝对和估至 $0.8599$［1，定理 1 和注 2］。他们还证明 $M(X)$ 没有有限极限。反过来，若其扩展实数上极限有限，Stechkin–Popov 的结果便推出全部非平凡零点位于临界线［1，第 4 节］。

= 从二倍区间积分到零点对之和

记 $ell=log 2$，令 $x=X e^t$、$H=X^(3/4)$。由黎曼定理，每个非平凡零点可写成 $rho=1/2+i gamma$，纵坐标随零点重数计入。令 $a_gamma=1/abs(rho)$、
$c_gamma=X^(i gamma)/rho$ 及 $S_H(t)=sum_(abs(gamma)<=H)c_gamma e^(i gamma t)$。截断显式公式［1，第 5.2 节］［2，定理 12.5］对充分大的 $x>=H$ 适用。在本区间 $X<=x<=2X$，故在 $0<=t<=ell$ 上一致有
$ frac(psi(X e^t)-X e^t,sqrt(X)) = -e^(t/2) S_H(t) + O(X^(-1/4)log^2 X). $ <explicit>
由零点计数与分部求和，$sum_(0<abs(gamma)<=H) a_gamma = O(log^2 H)$。素数幂处的单点取值不影响积分。将 @explicit 平方并代入 $dd x=X e^t dd t$，便有
$ M(X)=integral_0^ell e^(2t) abs(S_H(t))^2 dd t + O(X^(-1/4)log^4 X). $ <basic>

#pagebreak()
#sub[对数坐标上的上界函数]
取 $b=3$、$c=19/30$、$C=81/20$、$R=2b=6$。规定 $sinc(y)=sin(y)/y$ 且 $sinc(0)=1$。置 $W(t)=C sinc^2(b(t-c))$。在 $[0,ell]$ 上有 $abs(b(t-c))<pi$，且
$ frac(dd^2,dd t^2) log frac(e^(2t), sinc^2(b(t-c))) = 2b^2 (frac(1,sin^2 y)-frac(1,y^2)) >= 0, quad y=b(t-c). $ <convex>
不等式来自 $abs(sin y)<=abs(y)$，在 $y=0$，由正弦的幂级数得 $1/sin^2 y-1/y^2=1/3+O(y^2)$，故二阶导数延拓值是 $2b^2/3=6$。凸性将比值的上界归结为两个端点。区间计算分别给出比值小于 $4.031341$ 和 $4.043211$，均小于 $C=4.05$。因此 $W$ 在区间内盖住所需权重，在区间外非负。

#figure(image("window.svg", width: 95%, alt: "左图为原积分权重和平方 sinc 上界。右图为零点纵坐标差的三角权重，支撑为负六到六。"),
  caption: [左图虚线为原积分权重，实线为 $W$。右图为傅里叶变换模长除以 $C pi/b$ 后的三角形。])

采用 $hat(W)(v)=integral_(-infinity)^infinity W(t)e^(i v t) dd t$。将 $sinc(b t)$ 写成 $e^(i u t)$ 在 $[-b,b]$ 上的平均，两个区间指示函数的卷积给出
$ hat(W)(v)=frac(C pi,b)e^(i c v) (1-frac(abs(v),R))_+, quad (y)_+=max(y,0). $ <fourier>
对有限和 $S_H$ 展开 $integral_ℝ W(t) abs(S_H(t))^2 dd t$ 即可使用 @fourier。频差绝对值达到 6 的项恰好为零。

整体乘数记作 $D=C pi/b=27 pi/20$。在 @basic 右边对每个截断先使用 $W$，再对各系数取绝对值。由 @fourier 和 $abs(c_gamma)=a_gamma$ 得
$ limsup_(X -> infinity) M(X) <= D P_infinity, quad
P_infinity = sum_(gamma,eta) a_gamma a_eta (1-frac(abs(gamma-eta),R))_+. $ <global>
右边各项非负，下述估计同时证明收敛。记 $P_T$ 为上式中 $abs(gamma),abs(eta)<=T$ 的有限和。首个正纵坐标大于 14，因此两纵坐标异号时三角权重为零。

= 无限尾项的显式估计

#sub[把跨截断的零点对计入同一行]
取右连续计数 $N(v)$，即 $0<gamma<=v$ 的零点数，含重数。在跳点处，右极限保留下面的不等式。文献［1，推论 1］给出，对 $v>=2pi$ 有 $abs(N(v)-F(v))<=A log v$，其中 $A=0.28$，$F(v)=v/(2pi)(log(v/(2pi))-1)+7/8$。若 $v>T>=100$ 且 $0<=r<=R$，则 $v-r>=94>2pi$。从 $F'(v)=log(v/(2pi))/(2pi)$ 推出
$ N(v)-N(v-r) <= frac(r,2pi) log frac(v,2pi)+2 A log v. $ <local>
#pagebreak()
对 $r$ 从 0 到 $R$ 取平均，左边恰好是一侧各零点的三角权重之和。每个 $u=v$ 的出现贡献 1，$u=v-R$ 的贡献为 0。令 $h_1=R/(4pi)+2A$、$h_0=2A log(2pi)$，则
$ sum_(v-R<u<=v) (1-frac(v-u,R)) <= h_1 log frac(v,2pi)+h_0 . $ <near>
这里 $u$ 遍历正纵坐标。选一对中较大的正纵坐标为 $v>T$。有效项满足 $u>v-R$，从而 $a_v a_u <= 1/(v(v-R)) <= v^(-2)/(1-R/T)$。两个符号及两种次序合计至多给出因子 4。这个估计包含 $u<=T<v$ 的混合项，并允许等高项多计。因此高处有重零点时仍然适用。

#sub[求和到无穷远]
置 $L=log T$。文献［1，引理 5、6］分别给出
$ sum_(v>T) frac(1,v^2) <= frac(L,2pi T), quad
sum_(v>T) frac(log(v/(2pi)),v^2) <= frac(L^2-L,2pi T). $ <lehman>
#block(breakable: false)[将 @near 和 @lehman 合并，得到本计算使用的完整尾界
$ 0 <= P_infinity-P_T <= E(T)
  := frac(4(h_1 (L^2-L)+h_0 L), (1-R/T) 2pi T). $ <tail>]
两条引理分别要求 $T>=2pi e$ 和 $T>=4pi e$，本节的 $T>=100$ 同时满足。先对任一有限外截断使用同一尾估计，再依非负项的单调收敛取极限，即得 @tail。至此，定理 1 的数值部分归结为检查一个不等式 $D(P_T+E(T))<0.441968$。

= 有限计算与交叉验证

固定 $T=20000$。用 FLINT 的零点隔离例程得到截止高度以下的全部 $22491$ 个正纵坐标，并用零点计数例程核实总数［3，4］。最后一个计入的纵坐标位于 $(19999.2756,19999.2757)$，按序号隔离所得的第一个越界纵坐标位于 $(20000.1281,20000.1282)$。若 $0<gamma_1<dots<gamma_n<=T$，记 $a_j=(1/4+gamma_j^2)^(-1/2)$，则
$ P_T=2 sum_j a_j^2
  +4 sum_(j<k, 0<gamma_k-gamma_j<R) a_j a_k (1-frac(gamma_k-gamma_j,R)). $ <head>
对正纵坐标排序后只需累加 $143273$ 对满足条件的不同零点。其余同号对和全部异号对的权重为零。表 1 各列单独向上舍入至六位小数。

#figure(
 table(columns: (1fr,1fr,1.28fr,1.28fr,1.45fr), align: (right,right,right,right,right),
   stroke: none, inset: (x: 5pt, y: 4.8pt),
   table.hline(stroke: .8pt + ink),
   table.header([$T$], [$N(T)$], [$D P_T$], [$D E(T)$], [$D(P_T+E(T))$]),
   table.hline(stroke: .45pt + muted),
   [1,000], [649], [0.384344], [0.134315], [0.518659],
   [5,000], [4,520], [0.418059], [0.040652], [0.458711],
   [10,000], [10,142], [0.424408], [0.023757], [0.448164],
   [20,000], [22,491], [0.428239], [0.013730], [0.441968],
   table.hline(stroke: .8pt + ink)),
 caption: [四个截止高度下的有限和、尾界与最终上界。], kind: table)

主计算以中点和半径表示实数，所有初始常数均为整数或有理数。对 @head，程序既逐对直接求和，也以滑动窗口维护 $sum a_j$ 与 $sum gamma_j a_j$，两种求值所得区间相交。更精细的向上取整给出
$ D P_(20000) < 0.428238013, quad D E(20000) < 0.013729818 . $ <numbers>
@global、@tail 和 @numbers 给出 $limsup M(X) < 0.441967831 < 0.441968$，定理 1 得证。

#pagebreak()
#sub[逐区间的变号检查]
复核程序只取随附文件给出的中心位置，自行在网格 $10^(-10)$ 上选取宽度 $3 times 10^(-10)$ 的互不相交有理区间。在每个端点直接计算实值的 Hardy 函数 $Z(t)=e^(i theta(t)) zeta(1/2+i t)$ 的符号，其中 $theta(t)=op("Im") log Gamma(1/4+i t/2)-(t/2)log pi$。全部区间两端均异号。截止高度内的变号数恰等于零点计数例程所得的 $N(T)$，故每个区间恰含一个单零点，且按重数计已全部覆盖。截断以上另有一个区间变号，这独立核实了那里有一个零点。它紧接在最后一个计入的零点之后，则来自主程序按序号隔离的结果。复核程序改用这些较宽区间重算 @head 和完整上界，所得区间包含于 $(0.4419678299,0.4419678303)$。

#sub[精确整数证书]
置 $Q=10^10$、$S=10^17$、$B_0=6Q$。第 $j$ 个网格满足 $l_j<=Q gamma_j<=l_j+3$。取正整数 $w_j$ 使 $w_j^2(4l_j^2+Q^2)>=4S^2 Q^2$，则 $S a_j<=w_j$。对 $j<k$，三角因子至多为 $(B_0+l_j+3-l_k)_+/B_0$。由 @head 得到
$ P_T <= frac(2 B_0 sum_j w_j^2+4 sum_(j<k) w_j w_k (B_0+l_j+3-l_k)_+, B_0 S^2). $ <intcert>
Lean 重算的分子为 #text(size:10.5pt)[60583285803317646784955235382423270618469768]。利用 $27pi/20<4.2411500824$，即可单独重得 @numbers 的第一式。每行都检查了权重的平方不等式和删除过远行后的精确求和等式。

= 有限矩阵给出的第二条证明

另一种方法保留原积分权重。记
$ K(v)=integral_1^2 u^(1+i v) dd u=frac(4 e^(i v log 2)-1, 2+i v), quad
 B=sum_(gamma,eta) a_gamma a_eta abs(K(gamma-eta)). $ <Kdef>
文献［1，式（4）、推论 2 及注 2］给出绝对收敛和 $B<=0.8599$。把 @basic 的有限和展开后，一个有限零点子集 $S$ 与自身的项构成半正定二次型。若这部分的统一上界为 $U_S$，又记其逐项绝对值和为 $B_S$，则
$ limsup_(X->infinity) M(X) <= B-B_S+U_S . $ <replace>
事实上，对充分大的 $X$，$H$ 已包含 $S$，而有限展开中的其余项合计至多 $B-B_S$。负号前需要 $B_S$ 的下界。实际运算直接在区间内作减法。

取前 100 个正纵坐标及其负值，$m=200$。令矩阵 $K_S=(K(gamma_j-gamma_k))_(j,k)$，取 $v_j=overline(c_(gamma_j))$。由积分表示，$K_S$ 是 Gram 矩阵，有限项恰为 $v^ast K_S v$。取 $D_S=op("diag")(a_j^(3/10))$、$A_S=D_S K_S D_S$。
#block(breakable: false)[将 $v$ 写为 $D_S(D_S^(-1)v)$，由 Rayleigh 商和正半定性，对任意正整数 $q$ 有
$ U_S = (tr(A_S^q))^(1/q) sum_j a_j^(7/5)
  >= lambda_"max"(A_S) norm(D_S^(-1)v)^2 >= v^ast K_S v . $ <trace>]
$q=512$ 时，以球算术做 9 次矩阵平方即可取得迹的包围区间。下列开区间分别包住所列的实数量。

#figure(
 table(columns: (1.16fr,2.1fr), align: (left,right), stroke: none, inset: (x: 7pt, y: 4.6pt),
   table.hline(stroke: .8pt + ink),
   table.header([量], [验证所得的包围区间]),
   table.hline(stroke: .45pt + muted),
   [$B_S$], [$(0.424786506449, 0.424786506451)$],
   [$(tr(A_S^512))^(1/512)$], [$(0.710202350833, 0.710202350835)$],
   [$sum a_j^(7/5)$], [$(0.390927280248, 0.390927280250)$],
   [$U_S$], [$(0.277637473437, 0.277637473439)$],
   table.hline(stroke: .8pt + ink)),
 caption: [200 阶 Hermitian 矩阵证书。], kind: table)

代入 @replace 得 $limsup M(X)<0.712751$。例如，即使只采用文献［1］推论 2 正文中较宽的 $B<=0.8603$，同一证书仍给出小于 $0.713151$ 的上界。这个估计仅使用前 100 对共轭零点之间的相位约束。

= 结果的范围与复核材料

主定理沿用文献［1］的零点计数界及其既有验证。本文重新隔离的零点截至高度 20,000 之后的第一个零点。第 5 节则直接使用该文对完整绝对值和 $B$ 的估计。前一种改进来自积分权重的选择，后一种来自有限项之间的相位约束。两条证明都使用黎曼定理，均允许高处零点有重数，也允许纵坐标之间存在线性关系。文献［1，第 4 节］也用过 sinc 的幂来推导下界。本文将平移的平方 sinc 用于控制上界。

$0.441968$ 是 $M(X)$ 的渐近上界。给出适用于所有较大 $X$ 的具体起始阈值，以及确定真实的上极限，均有待进一步估计。对于平方 sinc 上界函数，去掉公共平移相位后，傅里叶变换非负。若允许各个零点的单位相位任意选取，可以令这个加权二次型的系数同相。因此进一步改进常数时，可以考察更贴近原积分的上界函数，或保留 $X^(i gamma)/rho$ 的实际相位关系。文献对照以［1］中的同一积分和同一归一化为基准。

#sub[复算]
复现包附 Python 源码、零点区间及原始 JSON 输出。验证依赖 #raw("python-flint==0.9.0")（本文使用的 FLINT 为 3.6.0）。首次安装后可离线运行。三个入口分别从头计算主证书、按变号复核零点、重算有限矩阵。

#block(fill: rgb("#f1f4f4"), inset: 8pt, width: 100%,
 text(size: 8.7pt)[#raw("python verify_window.py --height 20000 --bits 160\npython audit_brackets.py zeros-20000.tsv --bits 192\npython verify_gram.py --bits 192", block: true)])

数值表中的 $0.441967830073993…$ 是上界表达式的值。主验证从序号 1 起隔离零点。复核仅读取每个纵坐标的近似中心，并用另一套求值流程重新计算符号和有限和。两条程序使用同一套 Arb 区间运算内核［3，4］。在修订稿中，主计算以 160 位精度重跑，另两项以 192 位精度重跑。主方法的总上界表达式落在 $0.4419678300739930265638 plus.minus 4.47 times 10^(-23)$ 内。

#sub[形式化范围]
Lean 4.24.0 与对应版本的 mathlib 核验了整个区间上的窗口覆盖、有限和及其十进制上界、从计数估计推出的尾界，以及从单个窗口变换推到有限傅里叶和的步骤。配套项目以参数接收黎曼定理的证明。已核验的外部证明使用 Lean 4.33.1［6，7］。在同一环境中接入该证明，并形式化积分截断显式公式、窗口傅里叶恒等式、零点区间对应及计数与尾矩估计这四项输入，才能完成本文上界的端到端核验。矩阵法附区间算术证书。

#sub[参考文献]
#set par(leading: 0.52em, spacing: 0.6em)
#text(size: 9.4pt)[
［1］R. P. Brent, D. J. Platt, T. S. Trudgian. The mean square of the error term in the prime number theorem. _Journal of Number Theory_ *238* (2022), 740–762. #link("https://doi.org/10.1016/j.jnt.2021.09.016")[DOI 10.1016/j.jnt.2021.09.016].

［2］H. L. Montgomery, R. C. Vaughan. _Multiplicative Number Theory I. Classical Theory_. Cambridge University Press, 2006, Ch. 12, Theorem 12.5. #link("https://doi.org/10.1017/CBO9780511618314.014")[Chapter DOI].

［3］F. Johansson. Arb: efficient arbitrary-precision midpoint-radius interval arithmetic. _IEEE Transactions on Computers_ *66* (2017), 1281–1292. #link("https://doi.org/10.1109/TC.2017.2690633")[DOI 10.1109/TC.2017.2690633].

［4］FLINT Development Team. _Zeros of the Riemann zeta function_ and _python-flint_. #link("https://flintlib.org/doc/acb_dirichlet/zeta-zeros.html")[Certified zero isolation]. #link("https://python-flint.readthedocs.io/en/stable/acb.html")[Python interface].

［5］Levent Alpöge，2026 年 11 月 20 日公开的形式化证明。#link("https://alpo.ge/remark.pdf")[作者说明]。

［6］Lean 与 Mathlib 社区，2026 年 11 月 21 日。#link("https://leanprover-community.github.io/blog/posts/riemann-hypothesis/")[关于定理陈述与证明的联合核验声明]。

［7］Andrew V. Sutherland，麻省理工学院，2026 年 11 月 21 日。#link("https://math.mit.edu/~drew/grh/")[定理比对与独立内核核验记录]。
]
