# 一个欧氏实心环内的有限半径证书

## 1. 已知磁平衡与直接验证

采用 M. Landreman [arXiv:2609.26742v2](https://arxiv.org/abs/2609.26742v2) §2 的精确平衡。本文使用该文的几何构造，另外推导不可压缩能量控制以及半径的显式估计。置 $0<\epsilon<1$，$A=\sqrt{1+\epsilon}$，$C=\sqrt{1-\epsilon}$，并取
\[
 u=a_1-\epsilon/2,\quad v=a_2,\quad w=u+iv,\quad
 \gamma=\sqrt{1-4|w|^2},\quad H=(1+\gamma)/2,\quad L=\sqrt H .
\]
在 $|a|\le r<(1-\epsilon)/2$，设 $x=R(a,\theta)$ 由下式给出，
\[
 Z=x_1/A+i x_2/C=L e^{i\theta}+L^{-1}w e^{-i\theta},\qquad
 x_3=\operatorname{Im}(w e^{-2i\theta}),\qquad B(R)=R_\theta.
\]
令 $p_*+iq_*=w e^{-2i\theta}$，则
\[
 s=|Z|^2=1+2p_*,\qquad x_3=q_*,\qquad
 \theta=\arg Z-\arg(H+p_*+iq_*).
\]
$H$ 由 $p_*^2+q_*^2$ 算出，故确有光滑逆。从极坐标面积元及以上逆式，$|dx|=J\,da\,d\theta$，$J=AC=\sqrt{1-\epsilon^2}$，从而 $\operatorname{div}B=0$。又
\[
 (B\cdot\nabla)B=R_{\theta\theta}=-\nabla Q,\quad Q=\tfrac12(x_1^2+x_2^2+4x_3^2),
 \qquad Q+\tfrac12|B|^2=1-\epsilon^2/2+2|a|^2.
\]
所以 $p=p_{\rm ax}-2|a|^2$ 给出标量压强的真实磁平衡。各 $|a|=\rho>0$ 都嵌入为完整磁面，没有去掉共振面。$B$ 不消失，闭线周期均为 $2\pi$。轴为
\[
 x=(J\cos\theta,J\sin\theta,(\epsilon/2)\sin2\theta).
\]
该非平面闭曲线不能被非平凡欧氏连续单参数等距群保持。事实上，保持紧集的欧氏等距群有不动点，其非平凡连通一参数子群为绕固定轴的旋转，非轴点的轨道是平面圆。作为压力临界集的轴须被保持，若有此旋转群，该光滑连通一维闭曲线便须等于这样的圆。故该平衡无连续欧氏对称。

## 2. 计算能量不等式中的常数

按 01_closed_tube.md 的记号，
\[
 h=1-\epsilon^2/2+2|a|^2,\qquad
 k=R_{\theta u}\cdot R_v-R_{\theta v}\cdot R_u
 =-2(1+\gamma^{-1})+\frac{2\epsilon u}{H\gamma},\qquad
 k(0)=-4/J.
\]
$h$ 来自谐振子分量的平均动能。求 $k$ 可把横向两坐标按 $\cos\theta,\sin\theta$ 分解后计算 Wronskian，竖直分量贡献 $-2$。取 $\kappa=-4/J^2$，$G=(4+2/J)r$。以下限制 $0<r\le\epsilon/2$，$\rho=\epsilon/2+r<1/\sqrt8$。置
\[
 \gamma_0=\sqrt{1-4\rho^2},\quad H_0=(1+\gamma_0)/2,\quad
 D_* = 2+\frac{2+2\epsilon\rho/H_0}{\gamma_0}-\frac4J.
\]
则 $D=\sup |k-\kappa J|\le D_*$。确实，$-k$ 介于函数
\[
 F(x)=2+\frac{2+2\epsilon x/H(x)}{\sqrt{1-4x^2}},
 \qquad H(x)=(1+\sqrt{1-4x^2})/2
\]
在 $\epsilon/2-r,\epsilon/2+r$ 处的值之间。因 $1/H(x)$ 与 $(1-4x^2)^{-1/2}$ 在 $0\le x<1/2$ 有非负幂级数系数，$F$ 递增凸，且 $F(\epsilon/2)=4/J$。

下面以逆坐标矩阵的 Frobenius 范数平方上界控制 $1/m$。先在未伸缩的 $\operatorname{Re} Z,\operatorname{Im} Z,x_3$ 中计算，写 $\phi=\arg Z$，
\[
 d\theta=d\phi-P\,dp_*-K\,dq_*,
 \quad P=\frac{q_*(2p_*/\gamma-1)}{Hs},\quad K=\frac{H-p_*}{H\gamma}.
\]
这是上节 $\arg$ 逆式的微分。旋转不影响二次和，
\[
 |du|^2+|dv|^2=|dp_*-2q_*\,d\theta|^2+|dq_*+2p_*\,d\theta|^2
\]
作为度量二次型成立。对其加 $|d\theta|^2$ 后取迹，横向和竖直向的贡献分别为
\[
 T_h=s+(1+4|w|^2)(1/s+P^2s)+4q_* P s,\qquad
 T_v=1+(1+4|w|^2)K^2-4p_*K .
\]
有 $q_*P\le0$。再记
\[
 C_0=\rho(1+2\rho/\gamma_0)/H_0,\quad K_0=(1+\rho/H_0)/\gamma_0,\quad
 W=1+4\rho^2,\quad b=1-2\rho.
\]
于是 $|Ps|\le C_0$，$|K|\le K_0$。在 $s\in[1-2\rho,1+2\rho]$ 上，$s+W(1+C_0^2)/s$ 的大端值在左端。伸缩仅将横向迹至多放大到原来的 $1/(1-\epsilon)$ 倍。因此
\[
 \frac1m\le T=\frac{b+W(1+C_0^2)/b}{1-\epsilon}
          +1+WK_0^2+4\rho K_0,\qquad
 \Lambda\le \frac T4(D_*+\sqrt{D_*^2+4G^2}).
\]
以上界在整个实心环上成立。

## 3. 精确有理数证书

以下小数为向上舍入的界。verify_radius.py 只用 Python 标准库及整数平方根，把每个正根号包在有理区间里，并以有理算术做最后判断，无浮点抽样。verify_chart.py 另以 SymPy 有理函数消元复核平衡、通量和 $k$ 公式。命令为 python3 verify_radius.py 和 python3 verify_chart.py，结果存于 radius.txt 和 chart.txt。

| $\epsilon$ | $r$ | $T$ 上界 | $D_*$ 上界 | $G$ 上界 | $\Lambda$ 上界 |
|---:|---:|---:|---:|---:|---:|
| $1/2$ | $1/128$ | 12.58245889 | 0.03952553 | 0.04929220 | 0.45843650 |
| $1/4$ | $1/48$ | 6.33088804 | 0.03765590 | 0.12636649 | 0.46402043 |
| $1/8$ | $1/40$ | 5.03175028 | 0.02211644 | 0.15039527 | 0.40721824 |
| $1/16$ | $1/32$ | 4.61067960 | 0.01588033 | 0.18762243 | 0.45122538 |

**结论。** 各行对应的压强边界为 $\psi=r^2$，$\psi$ 指 Landreman §2 的磁面标号。取这些边界或其内侧任意正半径压强面为固定壁，等密度理想不可压缩 MHD 在同一保体磁冻结类内有
\[
 \|u(t)\|_2^2+\frac3{50}\|H(t)-B\|_2^2
 \le \|u(0)\|_2^2+\frac{97}{50}\|H(0)-B\|_2^2 .
\]
这里 $H(t)$ 回到动力学符号，表示演化磁场。半径只是经证明的范围，不能从表中读出临界半径或更外部的失稳。此处的固定壁和不可压缩条件皆有实质作用。
