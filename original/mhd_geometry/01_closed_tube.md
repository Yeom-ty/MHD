# 等周期闭磁力线周围的不可压缩非线性能量稳定性

**性质与范围。** 下文是本轮独立推导的命题与证明。使用通常的欧氏磁能、磁螺度和理想磁冻结，未作首创性断言。假设物质密度和磁导率均为一，外壁固定且完全导电，速度和磁场与壁相切。结论在磁冻结的同一拓扑类内成立，适用于任意振幅的保体同位变形。动力学估计在光滑解的存在区间内一致，不提供三维解的全局存在定理。

## 1. 问题及结论

记 $D_r=\{a=(a_1,a_2):|a|\le r\}$，$\mathbb T=\mathbb R/(2\pi\mathbb Z)$。在 $D_{r_0}\times\mathbb T$ 上设有光滑嵌入
\[
 x=R(a,\theta),\quad B(R)=R_\theta,\quad
 (\operatorname{curl}B)\times B=\nabla p,\quad
 \operatorname{div}B=0,\quad dp|_{a=0}=0.
\]
闭轨 $a=0$ 称为轴。这里等周期指由 $\dot x=B(x)$ 量得的周期，不要求几何弧长恒定。其他公共周期可先对 $B,p$ 作常数缩放。记 $\Omega_r=R(D_r\times\mathbb T)$，$E(H)=\tfrac12\|H\|_{L^2(\Omega_r)}^2$。允许任选坐标取向，正体积测度在坐标中记为 $\mu=J(a)\,da_1\,da_2\,d\theta$，其中 $J=|\det DR|$，由散度方程得 $\partial_\theta J=0$。

**定理 1。** 存在只取决于固定坐标管的常数 $C$，对任意 $0<r\le r_0$ 和任意保体微分同胚 $F$，只要 $F:\Omega_r\to\Omega_r$ 同位于恒等映射（同位中允许在边界滑动），均有
\[
 \left|E(F_*B)-E(B)-\tfrac12\|F_*B-B\|_2^2\right|
 \le Cr\,\|F_*B-B\|_2^2 .                                       \tag{1}
\]
推前的定义是 $(F_*B)(F(x))=DF(x)B(x)$。常数不涉及 $DF$ 的范数。若另有非退化压力轴，平面 Morse 引理允许先把压力面化作圆盘边界，然后按上述半径取壁。

**动力学推论。** 若 $Cr<1/2$，初始磁场 $H(0)=F_*B$，初速 $u(0)$ 散度为零且切壁，则理想不可压缩 MHD 的每个光滑解满足
\[
 \|u(t)\|_2^2+(1-2Cr)\|H(t)-B\|_2^2
 \le \|u(0)\|_2^2+(1+2Cr)\|H(0)-B\|_2^2 .                       \tag{2}
\]
对磁扩散为零的黏性系统，若壁条件容许光滑保体流且总能量不增，同式成立。理由是 $H(t)$ 由流映射复合 $F$ 推前 $B$ 得到，分别在初末时刻用 (1)。式 (2) 不要求位移小，不控制场的高阶导数或任意初始磁拓扑。磁扩散 $\eta>0$ 时不能直接套用。

## 2. 将力平衡变成一个闭轨积分

在坐标中取 $\alpha=R^*(B^\flat)$，$\flat$ 指欧氏度量降指标。恒等式 $\iota_B dB^\flat=dp$ 给出
\[
 \iota_{\partial_\theta}d\alpha=dp,\qquad \partial_\theta p=0,
 \qquad \mathcal L_{\partial_\theta}d\alpha=0.
\]
于是 $d\alpha$ 沿 $\theta$ 平移不变。对 $\alpha$ 取圆周平均得
\[
 \alpha=A(a)\cdot da+h(a)d\theta+df,\quad
 dA=k(a)\,da_1\wedge da_2,\quad h=\langle |B|^2\rangle_\theta,
 \quad dh=-dp.                                                     \tag{3}
\]
确切地说，原形式与平均形式之差闭，沿每条纵向圈积分为零，故恰当。轴上有 $dh(0)=0$。

取平面一形式 $\alpha_0$ 满足 $d\alpha_0=J(a)\,da_1\wedge da_2=\iota_{\partial_\theta}\mu$。记
\[
 \kappa=\frac{k(0)}{J(0)},\quad
 D=\sup_{D_r}|k-\kappa J|,\quad
 L=\sup_{D_r}|\nabla_a h|,\quad
 G=L+\frac{|\kappa|}{2}r\sup_{D_r}J,\quad
 m=\inf_{D_r\times\mathbb T}\lambda_{\min}(DR^\top DR).
\]
$D,L,G=O(r)$，$m$ 有统一正下界。下面将证明 (1) 中 $Cr$ 可换为实际数值
\[
 \Lambda=\frac{D+\sqrt{D^2+4G^2}}{4m}.                            \tag{4}
\]
也可选任意常数 $\kappa$ 直接使用 (4)，以轴值保证渐近阶。

用坐标写出 $F(a,\theta)=(Y(a,\theta),\theta+v(a,\theta))$，第二分量存在周期实提升 $v$，因为 $F$ 同位于恒等。下文将 $F,B$ 及向量场和它们在 $R$ 下的坐标表达共用符号。设 $b=F_*B-B$，其坐标分量记作 $(b^\perp,b^\theta)$，$\perp$ 只表示前两分量。则
\[
 (b^\perp,b^\theta)\circ F=(Y_\theta,v_\theta),\qquad
 U=\|b^\perp\|_{L^2(\mu)},\quad V=\|b^\theta\|_{L^2(\mu)},\quad
 m(U^2+V^2)\le\|b\|_2^2.                                          \tag{5}
\]
$\int df(b)\,d\mu=0$，因为 $b$ 无散且切壁。由 (3) 并利用 $F$ 保体，
\[
 \int B\cdot b\,dx-\kappa\int\alpha_0(b)\,d\mu
 =\int\!\left[(A-\kappa\alpha_0)(Y)Y_\theta+h(Y)v_\theta\right]\,d\mu .
\]
逐条闭轨取 $\bar Y=\langle Y\rangle_\theta\in D_r$。从 $\bar Y$ 到 $Y$ 作直线同伦，对第一项用 Stokes 定理，得
\[
 \left|\oint(A-\kappa\alpha_0)(Y)Y_\theta\,d\theta\right|
 \le \tfrac D2\int |Y-\bar Y|\,|Y_\theta|\,d\theta
 \le \tfrac D2\int |Y_\theta|^2\,d\theta.
\]
第二项减去 $h(\bar Y)v_\theta$ 后应用圆周 Poincaré 不等式，再对 $a$ 积分。故
\[
 \left|\int B\cdot b\,dx-\kappa\int\alpha_0(b)\,d\mu\right|
 \le \tfrac D2 U^2 + LUV.                                         \tag{6}
\]
尚有 $\alpha_0$ 的贡献。一般 $k(0)\ne0$，单靠上面的闭轨估计会留下不随 $r$ 缩小的项。这里正需要冻结磁通所带来的额外约束。

## 3. 相对螺度及细管中的势估计

**引理。** 在上述坐标下
\[
 \left|\int\alpha_0(b)\,d\mu\right|
 \le \tfrac r2\,(\sup J)\,UV.                                     \tag{7}
\]

**证明。** 先取 $\beta'=(F^{-1})^*\alpha_0-\alpha_0$。则 $d\beta'=\iota_b\mu$。$\alpha_0$ 在边界环面上的限制为闭形式，$F^{-1}$ 在边界同位于恒等，故 $\beta'$ 在边界恰当。因此每个横截面上 $\int_{D_r}J b^\theta da=0$。

令 $(w,q)=(J b^\perp,J b^\theta)$，在每个圆盘上解
\[
 \Delta_a\psi=q,\qquad\partial_n\psi=0,\qquad\int_{D_r}\psi=0,\qquad
 z=\mathcal J\nabla_a\psi,\quad \mathcal J(s,t)=(-t,s).
\]
则 $\operatorname{div}_a z=0$ 且 $z$ 的边界切向分量为零。由 $\operatorname{div}_a w+\partial_\theta q=0$ 可解
\[
 \nabla_a c=\partial_\theta z+\mathcal J w,\qquad c|_{\partial D_r}=0 .
\]
右端平面旋度为零，边界切向分量也为零，故确有此标量势。由 $c$ 的边值及 $\operatorname{div}_a\partial_\theta z=0$ 得 $\|\nabla_a c\|_2\le\|w\|_2$。因此
\[
 \beta=z\cdot da+c\,d\theta,\qquad d\beta=\iota_b\mu,\qquad
 \beta|_{\partial(D_r\times\mathbb T)}=0 .
\]
$\beta'-\beta$ 闭且在边界恰当，边界纵圈生成实心环的一阶同调，故 $\beta'-\beta$ 全域恰当。于是
\[
 \int(\alpha_0+\beta)\wedge d(\alpha_0+\beta)
 =\int (F^{-1})^*(\alpha_0\wedge d\alpha_0)
 =\int\alpha_0\wedge d\alpha_0 .
\]
第一步更换恰当项不影响积分，因为 $F_*B$ 切壁。又 $\beta$ 在边界限制为零，故
\[
 2\int\alpha_0(b)\,d\mu=-\int\beta(b)\,d\mu
 =-\int(z\cdot w+cq)\,da\,d\theta.                                 \tag{8}
\]
这给出了带通量的实心环中实际采用的规范。

为自足起见，以下给出足够的圆盘 Poincaré 常数。在单位盘上，零边值函数的常数可取 $\sqrt3/4$，零均值函数可取 $\sqrt{3/10}$。前者由正函数 $\phi=(1-s^2)(1-s^2/3)$ 及 $-\Delta\phi\ge(16/3)\phi$ 得到，$s$ 是径向变量，先对紧支光滑函数用 $f=\phi g$ 分部积分再稠密逼近。后者分角 Fourier 模式。径向零均值模式减去其在 $s=1$ 的值后，范数只增，故用前一常数。角频率 $|n|\ge1$ 时用
\[
 \varphi=s(1-5s^2/12+s^4/20),\quad \varphi'(1)=0,\quad
 -\varphi''-s^{-1}\varphi'+s^{-2}\varphi\ge(10/3)\varphi .
\]
把径向系数写成 $\varphi g$ 后对权 $s\,ds$ 分部积分，原点项由非零角频率系数的消失而为零，$s=1$ 处由 Neumann 条件消失。这就得出两个常数，其和小于一。

缩放到半径 $r$ 并对 Neumann 方程作能量估计可得
\[
 \|z\|_2\le r\sqrt{3/10}\,\|q\|_2,\qquad
 \|c\|_2\le r(\sqrt3/4)\|w\|_2 .
\]
这里均对 $da\,d\theta$ 取范数。代入 (8)，再以 $\|w\|_2\|q\|_2\le(\sup J)UV$ 得到 (7)。引理得证。

联合 (6) 与 (7)，交叉项绝对值至多为 $DU^2/2+GUV$。计算二元二次型的较大特征值并用 (5)，得到 (4) 和 (1)。

## 4. 稳定性所涉及的约束

这是磁能在光滑保体同位轨道上的一致二次增长，允许初始磁场经历任意保体同位的磁冻结。它也给出无穷小版本。令 $F_s$ 是由无散切壁位移 $\xi$ 生成的流，则二阶导数满足
\[
 \left.\frac{d^2}{ds^2}E((F_s)_*B)\right|_{s=0}
 \ge (1-2\Lambda)\|\operatorname{curl}(\xi\times B)\|_2^2 .
\]
右端不控制能保持磁场不变的重标记位移本身。对同一闭线平衡，可压缩能量原理的负方向可以具有非零散度，见 Issan 等 [arXiv:2611.07672v2](https://arxiv.org/abs/2611.07672v2) §4.3 及 Xie [DOI 10.83249/qpf9-2p98](https://doi.org/10.83249/qpf9-2p98) §8.5。那里用到的校正 $c\chi J_{\rm cur}$ 具有散度 $cJ_{\rm cur}\cdot\nabla\chi$，恰是产生负能量项所用的非零函数。这里的稳定性定理不覆盖那种位移。

一个完整非轴对称应用及有限半径算例见同目录 02_landreman.md。
