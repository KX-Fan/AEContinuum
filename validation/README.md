# 局部方程和数值核对

[返回快速使用说明](../README.md)

## 从磁面到 Fourier 矩阵

程序在静态、轴对称的理想 MHD 平衡上逐磁面求解局部连续谱。以下各式采用 SI 单位。完整推导见[物理模型说明](../physics-model.md)。

设 $\psi$ 为每弧度极向磁通， $dl$ 为极向弧长， $B_p$ 为极向场大小。下文 $q,F$ 取正的大小。程序用 $G=|\nabla\psi|^2=(RB_p)^2$， $F=|RB_\phi|$ 和 $B^2=B_p^2+B_\phi^2$。G-EQDSK 的 $B_p$ 来自二维磁通样条的一阶导数。对每个 $\psi_N$，选择包围磁轴的闭合等值线，按弧长重采样，再沿梯度把点投影回目标曲线。BOUT++ 的 $B_p$ 直接来自网格。几何一致性量为

$$
q_{\rm geom}=\frac{1}{2\pi}\oint\frac{|B_\phi|}{R B_p}\thinspace dl,\qquad
I=\frac{1}{2\pi}\oint B_p\thinspace dl,\qquad D=qF+I.
$$

取文件给出的 $q$ 确定共振位置。缺少 $q$ 时采用 $q_{\rm geom}$。若二者最大相对差超过 0.5% 则提示，超过 5% 停止并要求检查坐标、分辨率和单位。这是输入质量检查。BOUT++ 的 ShiftAngle 可能已由同一组场量积分生成，因此一致性检查无法单独检验该网格的物理平衡精度。

Boozer 极向角按下面的弧长积分构造，均匀采样时去掉重复端点。

$$
\theta_B(l)=2\pi\frac{\int_0^l (B^2/B_p)\thinspace dl'}{\oint (B^2/B_p)\thinspace dl'},\qquad
\rho_{\rm tor}^2=\frac{\int_0^{\psi_N}q(s)\thinspace ds}{\int_0^1 q(s)\thinspace ds}.
$$

第二式仅用于有完整 $q$ 剖面的 G-EQDSK。对 BOUT++ 局部网格使用原有归一化环向磁通（若有）。 $\psi_N=(\psi-\psi_{\rm axis})/(\psi_{\rm edge}-\psi_{\rm axis})$。

在同一磁面令 $Q=\mu_0\rho_m$， $\rho_m=A_i m_p n_i$， $\Pi=\mu_0(\Gamma P)$， $k=\mathrm{diag}(|n|q-m)$。对任一系数用 $[U] _ {ij}=\widehat{U} _ {m_i-m_j}$ 表示乘法算子。代码对 $U$ 做 FFT，等价于在该面投影到连续整数的 Fourier 基。改变角度起点或反向选择极向坐标不改变频率。

$$
H=\frac{G}{D},\qquad J=Q\frac{DG}{B^4},\qquad
K=\frac{2F}{B^3}\frac{\partial B}{\partial\theta_B},\qquad
L=\frac{D(\Pi+B^2)}{B^4}.
$$

冷模型的磁场弯曲项为 $A=k[H]k$，质量矩阵 $M=[J]$。慢声波近似（SSW）满足

$$
\left(A+\left[\Pi K^2/L\right]\right)\phi=\omega^2M\phi .
$$

`cold` 对应 $\Pi=0$。有限环径比和非圆截面使 $H,J$ 等含有极向 Fourier 分量。 $\Delta m=1$ 把相邻谐波耦合起来， $\Delta m=2$ 及更高项也参与。主程序保留所选 $m$ 带内的全部矩阵元。只有右图的虚线去掉了非对角元。常系数圆柱极限恢复

$$
f_m=\frac{|\thinspace |n|-m/q\thinspace |}{2\pi R_0}\frac{B_0}{\sqrt{\mu_0\rho_m}}.
$$

`full` 保留声波。设 $C=(-[K],k)$，引入满足 $[L]p=kx-[K]\phi$ 的变量 $x$。消去压强变量后，局部方程可写成厄米广义本征问题

$$
\left[
\begin{pmatrix}A&0\cr 0&0\end{pmatrix}
+\Pi C^\dagger [L]^{-1}C
\right]\binom{\phi}{x}
=\omega^2
\begin{pmatrix} M&0\cr 0&QD\thinspace \mathbb I\end{pmatrix}
\binom{\phi}{x}.
$$

程序通过线性求解应用 $[L]^{-1}$。剪切权重为 $\phi^\dagger M\phi/(\phi^\dagger M\phi+QD\thinspace x^\dagger x)$。它是用于绘图的极化指标，强杂化或严格简并处不宜把每个根硬分成两类。检验两种矩阵形式是否等价时，按频率升序比较全部根。所有频率用 $\sqrt{\omega^2}/(2\pi\thinspace 10^3)$ 转为 kHz。

## BOUT++ hybrid 的曲率压缩

`bout` 采用上面的单场矩阵，用网格的 $c=(\mathbf b\times\boldsymbol\kappa)\cdot\nabla\psi$（`bxcvx`，单位 T）代入 $K=2Dc/B^3$。曲率的符号在平方后消去。惯性来自 `Niexp`，压缩项使用 $\Gamma P=P_e+7P_i/4$ 或显式给出的 $\Gamma(P_i+P_e)$。不引入平行声波变量。三场方程的回代残差见[物理模型说明](../physics-model.md)第 4.2 节。

## 解析解与矩阵等价性检验

在项目根目录运行 `python -m unittest discover -s tests -v`。[测试程序](../tests/test_continuum.py)用合成磁面检验以下关系。

- **圆柱极限。** 固定磁场和几何系数，逐支核对上面的解析频率。离子密度增至四倍时，冷等离子体的频率降至原来的一半。
- **两谐波频隙。** 取 $H$ 为常数、 $J=J_0(1+2\epsilon\cos\theta_B)$，保留 $m=1,2$。在 $n=1$、 $q=1.5$ 的磁面上，设无耦合交叉频率为 $f_0$，耦合后的两支频率分别为 $f_0/\sqrt{1+\epsilon}$ 和 $f_0/\sqrt{1-\epsilon}$。
- **声波耦合。** `test_full_against_pressure_pencil` 通过极向直接求积组装保留压强变量的分块方程，将其全部本征频率与 `full` 消去压强后的结果逐一比较。

测试还覆盖极向角起点的平移、单个网格区间内的多次交叉、网格读取与单位换算。缺少本地算例数据时，相应的回归测试会自动跳过。

## 谐波截断与极向采样的收敛性

对 DIII-D #159243 的 DESC 平衡取 $n=4$，固定 546 个磁面，对 `ssw` 基准谱中低于 180 kHz 的 1092 个根进行收敛检查。把谐波余量由 8 增加至 14 阶，最大绝对变化为 0.00877 kHz。将极向采样数由 256 增至 512，最大绝对变化小于 0.0000287 kHz。这些变化只针对上述算例、频段和离散化参数。更高 $n$、更靠近分离面的磁面和更高频率应重新检查。

## 可选算例和复算

DIII-D #159243 算例需要自行准备 G-EQDSK 平衡和热剖面。`aecontinuum.__main__` 中的 `DEMO` 和 `PROFILE` 分别指定本地示例平衡与 CSV 路径，收敛检查和反剪切测试也使用这两个路径。剖面列为 `psi_n,ni_m3,ne_m3,Ti_eV,Te_eV`。密度单位为 $\mathrm{m}^{-3}$，温度单位为 eV。本例忽略快离子，对单价离子取 $n_i=n_e$。

本例使用 805 ms 的 DESC 513 × 513 平衡和上述热剖面。 $q_{\min}=2.945324$，位于 $\psi_N=0.244415$、 $\rho_{\rm tor}=0.444125$。慢声波近似下该面的最低分支由 $m=12$ 主导，频率为 **50.78 kHz**。这是局部连续谱值。程序不求全局 RSAE 的离散频率、增长率或径向模结构。

在反剪切的两侧， $m=12,13$ 的对角频率都在 $q=12.5/4=3.125$ 相交。加入几何耦合后得到两个不同的局部分裂。运行下方命令后，生成的 `spectrum.png` 右图放大外侧交点，灰色虚线为只保留同一矩阵对角元的结果。

| $\psi_N$ | $\rho_{\rm tor}$ | 下支 (kHz) | 上支 (kHz) | 局部分裂 (kHz) |
|---:|---:|---:|---:|---:|
| 0.094737 | 0.283850 | 75.47 | 107.26 | 31.78 |
| 0.415369 | 0.575030 | 65.53 | 133.81 | 68.29 |

每行给出一个磁面上最低两支的频差。判断一个频率区间能否容纳全局本征模，还要检查其他半径和其他分支。完整交点由求解器写入 `gaps.csv`。

~~~bash
python -m aecontinuum gfile/d3dg159243.00805_DESC_513x513 -n 4 --model ssw --color-m --fmax 180 -o results/desc_n4
python -m validation.convergence
~~~

另有两个 BOUT++ 算例脚本。`python -m validation.gtc_n456` 只需主说明中列出的 GTC 网格。`python -m validation.gtc_n6` 是早期的 80 kHz 交点检查，需要同一网格、`examples/rsae_n6_envelope.npz` 以及用 `-n 6 --mxg 2 --model bout --pad 12 -o results/bout_gtc_n6` 生成的 `continuum.npz`。80 kHz 是该检查的近似参考值，三幅对比图使用 79.42 kHz。
