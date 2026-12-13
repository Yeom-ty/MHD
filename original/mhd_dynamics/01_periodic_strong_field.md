# 任意方向强常磁场下三维周期黏性电阻 MHD 的全局强解

**本轮推导。** 下文给出一组显式的充分条件和证明，未主张文献优先权。两个耗散系数都必须正。三个空间方向都允许变化，速度与磁场可以独立指定。结论允许固定任意大的扰动，再按给出的界选择常背景磁场。计算只用于复核恒等式和参数。

## 1　定理

取 $\mathbb T^3=(\mathbb R/2\pi\mathbb Z)^3$ 和概率测度 $(2\pi)^{-3}dx$。考虑
\[
 \partial_tu+u\cdot\nabla u-\nu\Delta u+\nabla p=B\cdot\nabla B,\qquad
 \partial_tB+u\cdot\nabla B-\eta\Delta B=B\cdot\nabla u,\qquad
 \operatorname{div}u=\operatorname{div}B=0 .
\]
这里 $p$ 是总压，$\nu,\eta>0$。取无散 $H^1$ 初值，均值 $\bar u,\bar B$ 守恒。令
\[
 m=\min(\nu,\eta),\qquad D=\max(\nu,\eta)/m,\qquad
 a=\bar B/m,\quad A=\|a\|_{\ell^\infty(\{1,2,3\})}.
\]
令 $\tau=mt$。在坐标 $y=x-\bar u t$ 中把 $u-\bar u,B-\bar B$ 分别除以 $m$，得到 $v,b$。用
\[
 w^\sigma=v+\sigma b,\quad \sigma=\pm1,\qquad
 E^2=\sum_\sigma\|w^\sigma_0\|_2^2,\qquad U^2=\sum_\sigma\|\nabla w^\sigma_0\|_2^2.
\]
特别地 $E^2=2m^{-2}(\|u_0-\bar u\|_2^2+\|B_0-\bar B\|_2^2)$，$U$ 同理取导数。

**定理 1.** 取
\[
 M=\max\{1,2U e^{45E^2/2}\},\qquad
 K=\lceil (176M)^2\rceil .
\]
若
\[
 \boxed{\quad A\ge 40\pi M\,(DK+22\sqrt K\,M)\quad} \tag{1}
\]
则存在唯一全局强解，$w\in C([0,\infty);H^1)\cap L^2(0,\infty;H^2)$，正时间光滑。无需对 $\bar B$ 施加有理性或丢番图条件。令
\[
 Y(\tau)^2=\sum_\sigma\|\nabla w^\sigma(\tau)\|_2^2,\qquad
 Z(\tau)^2=\sum_\sigma\|\Delta w^\sigma(\tau)\|_2^2.
\]
则
\[
 Y(\tau)^2\le \tfrac32 U^2 e^{45E^2-5\tau/24},\qquad
 \int_0^\infty e^{5\tau/24}Z(\tau)^2\,d\tau\le \tfrac{24}{5} U^2 e^{45E^2} . \tag{2}
\]
同均值强解在任意共同满足 (1) 的初值有界集上有全时间 $H^1$ 稳定性，见第 6 节。若 $U=0$ 则常值解显然无需 (1)。

(1) 的右端为 $O(D(1+U)^3e^{135E^2/2})$，常数保守。核心在于常磁场把大部分对流三线性项变成可积分的振荡项，余下的相位带满足二维乘积估计。共振对流可以很强，并不要求它在极限中消失。

## 2　移坐标方程和精确相位

写 $T_h f(y)=f(y+h)$，$\mathbb P$ 为 Leray 投影，
$\alpha=(\nu+\eta)/(2m)$，$\beta=(\nu-\eta)/(2m)$。原方程给出
\[
 (\partial_\tau-\sigma a\cdot\nabla)w^\sigma
 =\alpha\Delta w^\sigma+\beta\Delta w^{-\sigma}
 -\mathbb P(w^{-\sigma}\cdot\nabla w^\sigma).
\]
设 $X^\sigma=T_{-\sigma a\tau}w^\sigma$，$T_\sigma=T_{-2\sigma a\tau}$。则
\[
 \partial_\tau X^\sigma=\alpha\Delta X^\sigma+\beta\Delta T_\sigma X^{-\sigma}
 -\mathbb P((T_\sigma X^{-\sigma})\cdot\nabla X^\sigma). \tag{3}
\]
两分量的扩散矩阵在每个频率可由常矩阵
$\left(\begin{smallmatrix}\alpha&\beta\\\beta&\alpha\end{smallmatrix}\right)$ 以相位作酉共轭，再乘 $-|k|^2$。正耗散矩阵的无量纲特征值为 $1,D$。以下先作有限频率球 Galerkin 截断，(3) 右端再投到该球。所有估计与球半径无关。

由平移等距和对流无散，令 $E_\tau=\|X(\tau)\|_2$（两分量平方和开根），有
\[
 \tfrac12(E_\tau^2)' +Y^2\le0,\qquad
 \int_0^\infty Y^2\,d\tau\le E^2/2,\qquad Y^2\le E_\tau Z\le E Z. \tag{4}
\]
取 $-\Delta X^\sigma$ 内积，对流中有一个完整导数项消去，得到
\[
 \tfrac12(Y^2)' +\mathcal D_1=-\mathcal T,\qquad \mathcal D_1\ge Z^2 ,
\quad
 \mathcal T=\sum_{\sigma,j}\int
 ((\partial_jT_\sigma X^{-\sigma})\cdot\nabla X^\sigma)\cdot\partial_jX^\sigma .
\]
用 $e^{ik\cdot y}$ Fourier 约定，$X_p^\sigma$ 表示系数，点积双线性，得到
\[
 \mathcal T=\sum_{\sigma,\ p+q+r=0}e^{-2i\sigma a\cdot p\,\tau}
 C_\sigma(p,q,r;X),\quad
 C_\sigma=-i(p\cdot r)(q\cdot X_p^{-\sigma})(X_q^\sigma\cdot X_r^\sigma). \tag{5}
\]
相位只依赖提供对流的 $p$。写 $f(k)=|k|(\sum_\sigma|X_k^\sigma|^2)^{1/2}$，则
$\sum_\sigma|C_\sigma|\le f(p)f(q)f(r)$，且 $\|f\|_{\ell^2}=Y,\ \||k|f\|_{\ell^2}=Z$。这也适用于三因子中一个换成导数的情形。

## 3　三个 Fourier 估计

**引理 1（沿一坐标求和）.** 对非负权重 $h(p)$，写 $p=(p_h,p_3)$，令 $W=\sup_{p_h}\|h(p_h,\cdot)\|_{\ell^2}$。对序列 $b$ 记 $b_*(p_h)=(\sum_{p_3}|b(p_h,p_3)|^2)^{1/2}$。有
\[
 \sum_{p+q+r=0}h(p)|b(p)c(q)d(r)|
 \le W\!\sum_{p_h+q_h+r_h=0} b_*(p_h)c_*(q_h)d_*(r_h).
 \tag{6}
\]
事实上先固定三个水平坐标，固定 $p_3$ 后对 $q_3$ 用 Cauchy，再对 $p_3$ 用 Cauchy。右边的二维卷积用 Young 估计，三因子任一取 $\ell^2$，另二取 $\ell^{4/3}$。对上面的 $f$，
\[
 \|f_*\|_{\ell^{4/3}}^2\le 6YZ . \tag{7}
\]
若 $Y>0$，取 $R=Z/Y\ge1$，Hölder 给出
\[
 \|f_*\|_{4/3}^2\le
 \left(\sum_{n\in\mathbb Z^2}(1+|n|^2/R^2)^{-2}\right)^{1/2}
 (Y^2+Z^2/R^2).
\]
括号内和不超过 $1+8\sum_{j\ge1}j(1+j^2/R^2)^{-2}\le8R^2$。最后一步用单峰函数 $s(1+s^2/R^2)^{-2}$ 的积分 $R^2/2$ 加其峰值 $9R/(16\sqrt3)$ 界住一维和。故 (7) 成立。对 $f1_{|k|\le K}$，(7) 的右边亦可改成 $6KY^2$。

置 $e=a/A$，重排坐标使 $|e_3|=1$。取
\[
 h_0(p)=1_{|e\cdot p|<1/2},\qquad
 h_1(p)=1_{|e\cdot p|\ge1/2}/|e\cdot p|
\]
（第二个权在带内定义为零）。在每条竖整数线上 $h_0$ 至多取一次非零值，故 $W_0\le1$。沿同一条线 $e\cdot p$ 成间距为 1 的等差数列，在正负半线的带外分别从绝对值至少 $1/2$ 开始，故
\[
 W_1^2\le 2\sum_{j\ge0}(j+1/2)^{-2}=\pi^2 . \tag{8}
\]
这里既没有对 $e$ 作连续旋转，也没有把斜平面误认作一个二维周期格。

**引理 2（高频三因子）.** 对整数 $K\ge1$，
\[
 \sum_{\substack{p+q+r=0\\\max(|p|,|q|,|r|)>K}} f(p)f(q)f(r)
 \le44K^{-1/2}YZ^2. \tag{9}
\]
按三个频率中模最小者分成三类，设它是 $p$。则 $|q||r|\ge\max(K,|p|)^2/2$，由三角不等式即得。先对 $q$ 用 Cauchy，代价为 $2 Z^2/\max(K,|p|)^2$。对 $p$ 再用 Cauchy。对整数 $K$，有
\[
 \sum_{p\ne0}\max(K,|p|)^{-4}
 \le (2K+1)^3K^{-4}+26\sum_{n>K}n^{-2}\le53/K
\]
（按 $\ell^\infty$ 壳计数）。因此常数 $6\sqrt{53}<44$ 即足。以下只用整数 $K$。

**引理 3（低频时间导数）.** 记 $P_K$ 为 $|k|\le K$ 投影。则
\[
 \|\nabla P_K\partial_\tau X\|_2\le (DK+22\sqrt K\,Y)Z . \tag{10}
\]
扩散项由矩阵算子范数直接给出。对零均值第一因子有
\[
 \|1_{|k|\le K}(g*h)\|_{\ell^2}
 \le 11\sqrt K\, \||k|g\|_{\ell^2}\|h\|_{\ell^2}.
\]
将 $g$ 的 $|p|\le K$ 部分取 $\ell^1$，用 $\sum_{0<|p|\le K}|p|^{-2}\le26K$。余项在每个输出频率由 Cauchy 控制为 $K^{-1}\||k|g\|_2\|h\|_2$，输出点数不超过 $(2K+1)^3$。两项的系数和小于 $11\sqrt K$。取 $x(k)=(\sum_\sigma|X_k^\sigma|^2)^{1/2}$，非线性导数的系数模由
$(|k|x)*(|k|x)+x*(|k|^2x)$ 控制。前项用 $\||k|^2x\|_2\||k|x\|_2$，后项相同。投影和相位平移不增该界。由此得 (10)。

## 4　三线性修正与闭合

把 (5) 分为高频部分（至少一项严格大于 $K$）、余下的低频带内部分和低频带外部分。前两部分分别由 (9) 和 (6)–(7) 界为
\[
 44K^{-1/2}Y Z^2,\qquad 6Y^2 Z .
\]
对低频带外部分 $\mathcal T_{\rm out}$ 引入实值修正
\[
 Q=\sum_{\substack{\sigma,\ p+q+r=0\\|p|,|q|,|r|\le K\\|e\cdot p|\ge1/2}}
 \frac{e^{-2i\sigma a\cdot p\,\tau}}{-2i\sigma a\cdot p}\,
 C_\sigma(p,q,r;X).
\]
对称频率项互为共轭。$Q'=\mathcal T_{\rm out}+\mathcal R$，余项 $\mathcal R$ 正好是把 $C_\sigma$ 中三个 $X$ 依次换成 $\partial_\tau X$ 的和。由 (6)–(10)
\[
 |Q|\le \frac{3\pi K}{A}Y^3,\qquad
 |\mathcal R|\le\frac{9\pi}{A}(DK+22\sqrt K\,Y)Y Z^2. \tag{11}
\]
第一式对两个因子使用 $6KY^2$。第二式对受时间导数的因子取 $\ell^2$，另二因子用 $6YZ$，无论导数落在哪个因子都可如此处理。特别是 $\beta\ne0$ 时，(10) 对振荡交叉扩散只取大小，未对它再求一次时间导数。

设 $Y\le M$。用 (1) 及 $K$ 的选择，高频部分至多为 $Z^2/4$，$|\mathcal R|\le Z^2/4$，$|Q|\le 3Y^2/40$。令
$F=Y^2/2+Q$，则
\[
 \tfrac25Y^2\le F\le\tfrac35Y^2,\qquad
 F'+Z^2/4\le 36Y^4\le90Y^2 F , \tag{12}
\]
其中用了 $6Y^2 Z\le Z^2/4+36Y^4$。由 $Z^2\ge Y^2\ge5F/3$，
\[
 F'+Z^2/8+(5/24)F\le90Y^2F .
\]
乘以 $\exp(5\tau/24-90\int_0^\tau Y^2)$ 并用 (4)，即得 (2)。特别地 $Y^2\le(3/8) M^2$，从初时出发的连续性论证闭合。若初值作 Galerkin 截断，则用原初值的 $M,K$ 即可。

## 5　从有限维到原方程

上述 Galerkin 方程是有限维光滑常微分方程，由 (4) 全局存在。由 (2)，在任意有限区间上 $X$ 一致有界于 $L^\infty H^1\cap L^2 H^2$。式 (3) 又给出 $\partial_\tau X$ 一致有界于 $L^2L^2$，因为
$\|X\|_\infty\|\nabla X\|_2\le C\|X\|_{H^2}\|\nabla X\|_2$，平移不改范数。空间紧性与时间导数界给出子列强收敛于 $L^2H^1$，平移后的乘积按分布收敛，极限满足 (3)。也可从时间等距连续性和空间紧性取得 $C_\tau L^2$ 收敛。用 $L^2H^2\cap H^1L^2\hookrightarrow C H^1$ 得强初值和 $H^1$ 连续性。(2) 经弱下半连续性传到极限。逆平移和反归一化恢复 MHD，总压由 Leray 投影补部恢复，差一个时间函数。磁感应方程中 $u\cdot\nabla B-B\cdot\nabla u$ 自身无散。正时间光滑性由正黏性、正电阻 MHD 的标准强解抛物正则化给出。

## 6　稳定性

对同 $a$ 的两个解 $X,\widetilde X$，差 $d=X-\widetilde X$。用 $-\Delta d$ 测试差方程。对流差分成 $(T_\sigma X^{-\sigma})\cdot\nabla d^\sigma$ 和 $(T_\sigma d^{-\sigma})\cdot\nabla\widetilde X^\sigma$。用
\[
 \|X\|_\infty^2\le C YZ,\quad
 \|d\|_6\le C\|\nabla d\|_2,\quad
 \|\nabla\widetilde X\|_3^2\le C\widetilde Y\widetilde Z.
\]
首式可由 Fourier 求和分界 $|k|=Z/Y$ 得到。于是
\[
 (\|\nabla d\|_2^2)' +\|\Delta d\|_2^2
 \le C(YZ+\widetilde Y\widetilde Z)\|\nabla d\|_2^2 .
\]
用 (2)、(4) 和 Cauchy，右侧系数的全时间积分至多为
$C(EU e^{45 E^2/2}+\widetilde E\widetilde U e^{45\widetilde E^2/2})$。这给出唯一性、初值 Lipschitz 稳定性及差的指数衰减（用一半耗散吸收 $\|\nabla d\|_2^2/2$）。对 Leray–Hopf 弱解的弱强唯一性亦由 $X\in L^2L^\infty$ 与通常的差能量法成立。

## 7　已知结果与边界

- 这里条件落在**给定三维周期盒上的均值磁场**。背景由初值决定，固定均值为零的任意 MHD 初值不满足该条件。它也不给出 $\nu=0$ 或 $\eta=0$ 的结论。
- F. Jiang, X. Ren, Y. Zhou, [On Global-in-time Solutions of Incompressible MHD Equations with Small Alfvén Numbers](https://arxiv.org/abs/2604.23735)，见导言 (1.1)–(1.3) 及其 Cauchy 问题，在 $\mathbb R^n$ 研究正黏性、正电阻及小 Alfvén 数。周期盒上的精确共振使线性化一般不成立。本文直接保留这些项。
- [arXiv:2111.09670](https://arxiv.org/abs/2111.09670) 处理周期非电阻大扰动问题，所用背景条件和正则度不同。[arXiv:2505.20086](https://arxiv.org/abs/2505.20086) 研究大周期盒极限与黏性 Alfvén 波。上述对照用于明确对象范围，未作穷尽性检索。

## 8　有理数复算

同目录运行 `python3 check_triad.py` 可重建 `triad_certificate.json`。Python 3.10 以上，仅标准库。取半径 3 的 Galerkin 球、半径 2 的分界、三个正负不同的扩散差以及三种斜率。每例在 122 个非零频率上取共轭对称的无散高斯整数系数，按原 Leray 投影方程直接算导数，再经 (5) 独立算梯度能量变化。对修正量还以四次插值核验相位与振幅的一阶变分。每例 13,284 个带分量符号的有序三元组，能量、梯度能量、修正导数和修正能量的残差全为有理数零。小球算例核对恒等式的符号、数值因子及投影，不以此验证无穷维存在定理。
