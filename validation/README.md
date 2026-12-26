# 局部方程和数值核对

[返回快速使用说明](../README.md)

## 从磁面到 Fourier 矩阵

采用轴对称、静态、理想 MHD。对应 MAS 的 `src/alcon_interface.m` 和 `src/alcon_solver.m`，用 SI 单位重写。物理算例参考 J. Bao 等，*MAS: a versatile Landau-fluid eigenvalue code for plasma stability analysis in general geometry*，Nuclear Fusion **63**, 076021 (2023)，第 6 节。论文图 11 叠加了连续谱和离散模信息。本工具仅计算连续谱。

设 $\psi$ 为每弧度极向磁通，$dl$ 为极向弧长，$B_p$ 为极向场大小。下文 $q,F$ 取正的大小。程序用 $G=|\nabla\psi|^2=(RB_p)^2$，$F=|RB_\phi|$ 和 $B^2=B_p^2+B_\phi^2$。G-EQDSK 的 $B_p$ 来自二维磁通样条的一阶导数。对每个 $\psi_N$，选择包围磁轴的闭合等值线，按弧长重采样，再沿梯度把点投影回目标曲线。BOUT++ 的 $B_p$ 直接来自网格。几何一致性量为

$$
q_{\rm geom}=\frac{1}{2\pi}\oint\frac{|B_\phi|}{R B_p}\,dl,\qquad
I=\frac{1}{2\pi}\oint B_p\,dl,\qquad D=qF+I.
$$

取文件给出的 $q$ 确定共振位置。缺少 $q$ 时采用 $q_{\rm geom}$。若二者最大相对差超过 0.5% 则提示，超过 5% 停止并要求检查坐标、分辨率和单位。这是输入质量检查。BOUT++ 的 ShiftAngle 可能已由同一组场量积分生成，因此一致性检查无法单独检验该网格的物理平衡精度。

Boozer 极向角按下面的弧长积分构造，均匀采样时去掉重复端点。

$$
\theta_B(l)=2\pi\frac{\int_0^l (B^2/B_p)\,dl'}{\oint (B^2/B_p)\,dl'},\qquad
\rho_{\rm tor}^2=\frac{\int_0^{\psi_N}q(s)\,ds}{\int_0^1 q(s)\,ds}.
$$

第二式仅用于有完整 $q$ 剖面的 G-EQDSK。对 BOUT++ 局部网格使用原有归一化环向磁通（若有）。$\psi_N=(\psi-\psi_{\rm axis})/(\psi_{\rm edge}-\psi_{\rm axis})$。

在同一磁面令 $Q=\mu_0\rho_m$，$\rho_m=A_i m_p n_i$，$\Pi=\mu_0(\Gamma P)$，$k=\mathrm{diag}(|n|q-m)$。对任一系数用 $[U]_{ij}=\widehat{U}_{m_i-m_j}$ 表示乘法算子。代码对 $U$ 做 FFT，等价于在该面投影到连续整数的 Fourier 基。改变角度起点或反向选择极向坐标不改变频率。

$$
H=\frac{G}{D},\qquad J=Q\frac{DG}{B^4},\qquad
K=\frac{2F}{B^3}\frac{\partial B}{\partial\theta_B},\qquad
L=\frac{D(\Pi+B^2)}{B^4}.
$$

冷模型的磁场弯曲项为 $A=k[H]k$，质量矩阵 $M=[J]$。慢声波近似（SSW）满足

$$
\left(A+\left[\Pi K^2/L\right]\right)\phi=\omega^2M\phi .
$$

`cold` 对应 $\Pi=0$。有限环径比和非圆截面使 $H,J$ 等含有极向 Fourier 分量。$\Delta m=1$ 把相邻谐波耦合起来，$\Delta m=2$ 及更高项也参与。主程序保留所选 $m$ 带内的全部矩阵元。只有右图的虚线去掉了非对角元。常系数圆柱极限恢复

$$
f_m=\frac{|\,|n|-m/q\,|}{2\pi R_0}\frac{B_0}{\sqrt{\mu_0\rho_m}}.
$$

`full` 保留声波。设 $C=(-[K],k)$，引入满足 $[L]p=kx-[K]\phi$ 的变量 $x$。消去压强变量后，原始 MAS 局部方程可写成 Hermitian 广义本征问题

$$
\left[
\begin{pmatrix}A&0\\0&0\end{pmatrix}
+\Pi C^\dagger [L]^{-1}C
\right]\binom{\phi}{x}
=\omega^2
\begin{pmatrix} M&0\\0&QD\,\mathbb I\end{pmatrix}
\binom{\phi}{x}.
$$

程序通过线性求解应用 $[L]^{-1}$。剪切权重为 $\phi^\dagger M\phi/(\phi^\dagger M\phi+QD\,x^\dagger x)$。它是用于绘图的极化指标，强杂化或严格简并处不宜把每个根硬分成两类。它和 MAS 的分支标记算法不同。测试直接比较排序后的全部频率。所有频率用 $\sqrt{\omega^2}/(2\pi\,10^3)$ 转为 kHz。

## BOUT++ hybrid 的曲率压缩

`bout` 采用上面的单场矩阵，用网格的 $c=(\mathbf b\times\boldsymbol\kappa)\cdot\nabla\psi$（`bxcvx`，单位 T）代入 $K=2Dc/B^3$。曲率的符号在平方后消去。惯性来自 `Niexp`，压缩项使用 $\Gamma P=P_e+7P_i/4$ 或显式给出的 $\Gamma(P_i+P_e)$。不引入平行声波变量。下面的 MAS 对照只覆盖 `ssw` 和 `full`。

## 参考数据如何得到

在 MAS 源码目录下，使用 MATLAB R2023a 单线程，在临时工作目录执行 `src/runme_bao_23nf_figure12.m` 的连续谱部分，至 `alcon = alcon_solver` 为止。将 `src` 加入 MATLAB 路径并把 `datapath` 指向原始 `input/`。径向、极向点数改成 129、1280，其他主要参数保留 $n=4$、$m=-25,\ldots,-9$、$A_i=2$、$\Gamma_i=7/4$、$\Gamma_e=1$、$n_f=T_f=0$。没有调用全局本征模求解。参考平衡来自 `spdata_rsae.dat`，该 MATLAB 脚本没有直接读取新的 DESC 文件。

MAS 的 `psiw/ped` 为 0.98。脚本中的 0.01–0.98 给出相对 `ped` 的 $\psi_N=0.0098$–0.9604。比较时使用 MATLAB 实际输出的磁面位置。下面的 MATLAB 片段说明参考字段和量纲，可在已计算到 `alcon_solver` 后执行。

~~~matlab
global unit
ref.psi = grids.psi * eq.fx / spdata.ped;
ref.q = grids.qpsi;
ref.rho = grids.r;
ref.funit = unit.f_VA_proton_R0_inv / 1000;
ref.ssw = sort(alcon.Omeg_freq_sort.saw1, 2) * ref.funit;
ref.full = sort(alcon.Omega_tor_full, 2) * ref.funit;
save('reference.mat', '-struct', 'ref', '-v7');
~~~

可选的参考数组 `validation/mas_n4.npz` 保存上述六个字段。`ssw` 对应无抗磁漂移的 `saw1`。原算例中另有含漂移的 `saw2`，两者不可混用。MAS 使用其内置的近似单位常数与插值，Python 使用 SciPy 的 SI 常数，背景剖面用 PCHIP。Python 对照采用 $m=9,\ldots,25$，与正常出图的自动扩展带宽分开。

## 数值结果

按同一磁面、同一模型、同一频率升序序号配对，以 **MAS 频率低于 180 kHz** 为筛选条件，统计绝对差。full 包含很多声波根，所以其中位差不能代表单独的 Alfvén 分支精度。这是跨平衡与离散化的数值核对，未拟合任何频率。

| 输入 | 模型 | 配对数 | 中位差 (kHz) | 95% 分位差 (kHz) | 最大差 (kHz) |
|---|---|---:|---:|---:|---:|
| DESC 513 | ssw | 258 | 0.08190 | 0.22971 | 0.75924 |
| EFIT 129 | ssw | 258 | 0.05638 | 0.09824 | 0.10869 |
| DESC 513 | full | 2451 | 0.00634 | 0.10069 | 0.75013 |
| EFIT 129 | full | 2451 | 0.00360 | 0.05971 | 0.10907 |

运行对照脚本可在指定输出目录中得到逐点数据 `comparison.csv`。与 MAS 的最大 $|q|$ 之差分别为 0.002833 和 0.000186。对比不同 $q$ 的反剪切平衡时，不能将偏差全部归因于算法。

在正常出图的 DESC 546 个磁面上，对基准 ssw 谱低于 180 kHz 的 1092 个根进行了收敛检查。把谐波余量由 8 增加至 14 阶，最大绝对变化为 0.00877 kHz。将极向采样数由 256 增至 512，最大绝对变化为 0.0000287 kHz。这些变化只针对上述算例、频段和离散化参数。更高 $n$、更靠近分离面的磁面和更高频率应重新检查。

## 可选算例和复算

从项目根目录运行 `python -m unittest discover -s tests -v`。圆柱极限、两谐波解析频隙、密度缩放、角度平移、反复交叉、两类网格读取和 full 矩阵等价性均使用合成输入。缺少对应参考文件时，测试套件会跳过下面两项回归测试。

- DESC 反剪切测试使用 `gfile/d3dg159243.00805_DESC_513x513` 和 `examples/159243_mas.csv`。
- MAS 频率对照还需要 `validation/mas_n4.npz`。如果已有 MATLAB 参考输出，可按下方命令直接使用 `reference.mat`。

上述 CSV 从 MAS 的 `input/profile_rsae.dat` 取第 1、7、8、6 列。按 `runme_bao_23nf_figure12.m` 和 `eqdata_interface.m`，第一列为归一化极向磁通，电子密度的数值以 $\mathrm{cm}^{-3}$ 给出，乘 $10^6$ 换成 SI。原文件尾部的密度单位注释和轴值不一致，这里依据 MAS 的轴值和归一化代码。该算例把快离子置零，对单价离子取 $n_i=n_e$，所以没有直接采用第 12 列的实验热离子密度。

本例使用 805 ms 的 DESC 513 × 513 平衡和 MAS 热背景剖面。$q_{\min}=2.945324$，位于 $\psi_N=0.244415$、$\rho_{\rm tor}=0.444125$。慢声波近似下该面的最低分支由 $m=12$ 主导，频率为 **50.78 kHz**。这是局部连续谱值。程序不求全局 RSAE 的离散频率、增长率或径向模结构。

在反剪切的两侧，$m=12,13$ 的对角频率都在 $q=12.5/4=3.125$ 相交。加入几何耦合后得到两个不同的局部分裂。运行下方命令后，生成的 `spectrum.png` 右图放大外侧交点，灰色虚线为只保留同一矩阵对角元的结果。

| $\psi_N$ | $\rho_{\rm tor}$ | 下支 (kHz) | 上支 (kHz) | 局部分裂 (kHz) |
|---:|---:|---:|---:|---:|
| 0.094737 | 0.283850 | 75.47 | 107.26 | 31.78 |
| 0.415369 | 0.575030 | 65.53 | 133.81 | 68.29 |

每行给出一个磁面上最低两支的频差。判断一个频率区间能否容纳全局本征模，还要检查其他半径和其他分支。完整交点由求解器写入 `gaps.csv`。

~~~bash
python -m aecontinuum gfile/d3dg159243.00805_DESC_513x513 -n 4 --profile examples/159243_mas.csv --color-m --fmax 180 -o results/desc_n4
python -m validation.compare_mas -o results/validation_desc
python -m validation.compare_mas gfile/d3dg159243.00805 --reference reference.mat -o results/validation_efit
python -m validation.convergence
~~~

对照脚本采用 DIII-D #159243 的 $n=4$ 设置和热剖面。更换放电时需要同步更新算例参数。请自行准备平衡、剖面和参考数组，仓库不分发这些数据。

另有两个 BOUT++ 算例脚本。`python -m validation.gtc_n456` 只需主说明中列出的 GTC 网格。`python -m validation.gtc_n6` 是早期的 80 kHz 交点检查，需要同一网格、`examples/rsae_n6_envelope.npz` 以及用 `-n 6 --mxg 2 --model bout --pad 12 -o results/bout_gtc_n6` 生成的 `continuum.npz`。80 kHz 是该检查的近似参考值，三幅对比图使用 79.42 kHz。
