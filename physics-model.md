# 托卡马克 Alfvén 连续谱的计算模型

## 1. 三联图采用的物理模型与控制方程

DIII-D #159243 的 $n=4,5,6$ 三联图采用 `model="bout"`。在静态、轴对称的平衡上，将 BOUT++ 三场简化磁流体力学（MHD）方程线性化，取理想、径向短波长极限。热离子提供惯性，磁力线弯曲和测地曲率引起的热压缩提供恢复力。模型关闭平行声波，保留不同极向谐波之间的耦合。

### 每个磁面上求什么

固定极向磁通 $\psi$ 和环向模数 $n$，记安全因子为 $q$。用 $\theta_B,\zeta_B$ 表示 Boozer 极向角和环向角。取时间因子 $e^{-i\omega t}$，令剪切变量 $\Phi=B\phi$，其中 $\phi$ 为 BOUT++ 三场方程中的电势变量。其空间部分满足

$$
-\mathcal{D}(H\mathcal{D}\Phi)+N\Phi=\omega^2 J\Phi,\qquad \mathcal{D}=\partial_{\theta_B}+q\thinspace \partial_{\zeta_B}.
$$

写成 $\Phi=u(\theta_B)e^{-i|n|\zeta_B}$ 后， $\mathcal{D}$ 对振幅的作用为 $\partial_{\theta_B}-i|n|q$，边界条件为 $u(\theta_B+2\pi)=u(\theta_B)$。各磁面独立求出一组 $\omega_j^2(\psi)$。沿半径排列 $f_j=\sqrt{\omega_j^2}/(2\pi)$，就得到连续谱的各支。

### 三项系数的物理含义

令 $G=|\nabla\psi|^2$， $D$ 为第 2 节定义的磁面几何系数， $B$ 为局部磁场强度。下式采用 SI 单位。

$$
H=\frac{G}{D},\qquad J=\frac{\mu_0\rho_m DG}{B^4},\qquad N_{\rm bout}=\frac{4\Pi D c^2}{B^4(1+\Pi/B^2)} .
$$

**磁张力与惯性。** $H$ 给出磁力线弯曲的权重， $J$ 是惯性权重。质量密度取 $\rho_m=A_i m_p n_i$，其中 $m_p$ 是质子质量。本例取 $A_i=2$，离子数密度 $n_i$ 来自网格 `Niexp`。

**热压缩。** $N$ 来源于压强和涡量之间的曲率耦合。本例假设三组模拟都采用 `GK_gamma` 闭合， $\Pi=\mu_0(P_e+7P_i/4)$。 $c=(\mathbf{b}\times\boldsymbol{\kappa})\cdot\nabla\psi$ 取自网格 `bxcvx`。第 3 节逐步推导磁面方程，第 4 节给出矩阵和回代检验。

| 选项 | 剪切波的压缩项 | 独立声波分支 | 适用场景 |
|---|---|---|---|
| `cold` | 置零，保留几何耦合 | 无 | 检验磁张力和惯性 |
| `bout` | 网格曲率与四个热剖面 | 无 | 复现本例三联图 |
| `ssw` | 由场强的极向导数重建曲率 | 无 | MAS 理想慢声波近似 |
| `full` | 联立剪切与平行声学变量 | 有 | 研究两类局部谱的混合 |

复现三联图需显式选择 `bout`。`auto` 有热压闭合时选 `ssw`，只有密度时选 `cold`。

> **适用范围**　本例忽略平衡流、抗磁漂移、快离子动态响应、有限回旋半径、Landau 闭合及显式耗散。模拟频率只用于叠图和寻找交点。局部求解不施加径向边界条件，不能给出全局反剪切 Alfvén 本征模（RSAE）的离散频率、模结构或增长率。

## 2. 从磁面几何求平行波数

### 磁通和角坐标

$\psi$ 是每弧度极向磁通， $dl$ 是极向截面上的弧长元。令 $R$ 为到对称轴的距离， $B_p$ 为极向场大小， $B^2=B_p^2+B_\phi^2$。用磁轴和边界处的磁通定义径向坐标， $\Phi_N$ 表示归一化环向磁通。

$$
\psi_N=\frac{\psi-\psi_{\rm axis}}{\psi_{\rm edge}-\psi_{\rm axis}},\qquad \rho_{\rm tor}=\sqrt{\Phi_N},\qquad G=|\nabla\psi|^2=(RB_p)^2 .
$$

BOUT++ 局部网格优先使用已有的环向磁通映射。缺少映射时可用 $\psi_N$，避免把网格两端当成磁轴和边界。对 G-EQDSK，程序在包围磁轴的闭合磁面上重建场量，由全域 $q$ 积分求 $\Phi_N$。

$$
F=|RB_\phi|,\qquad D=qF+\frac{1}{2\pi}\oint B_p\thinspace dl,\qquad q_{\rm geom}=\frac{1}{2\pi}\oint\frac{|B_\phi|}{RB_p}\thinspace dl .
$$

程序取 $q\gt 0$，两角按正螺距约定选向。本例 $q=|\mathrm{ShiftAngle}|/(2\pi)$，其中扭转角未经折回， $dl=|\mathrm{hthe}\times\mathrm{dy}|$。其他网格也可读 `q`、`qpsi`，缺失时用 $q_{\rm geom}$。若 $q=q_{\rm geom}$ 且 $F$ 是磁面函数，代入 $F=R|B_\phi|$ 可得

$$
2\pi D=\oint\left(B_p+\frac{B_\phi^2}{B_p}\right)dl=\oint\frac{B^2}{B_p}\thinspace dl .
$$

### 沿场相位如何变化

记 $s_\parallel$ 为沿磁力线的弧长。令 $\mathbf{b}=\mathbf{B}/B$。由 $dl/ds_\parallel=B_p/B$ 和直磁力线条件 $d\zeta_B/d\theta_B=q$，可得

$$
\theta_B(l)=2\pi\frac{\int_0^l(B^2/B_p)\thinspace dl'}{\oint(B^2/B_p)\thinspace dl'},\qquad
\frac{d\theta_B}{ds_\parallel}=\frac{B}{D},\qquad
\nabla_\parallel=\mathbf{b}\cdot\nabla=\frac{B}{D}\mathcal{D} .
$$

对空间相位 $S_m=m\theta_B-|n|\zeta_B$，平行波数等于沿场单位长度内的相位变化。定义代码使用的无量纲因子 $k_m=|n|q-m$，则

$$
k_{\parallel,m}(\psi,\theta_B)=\mathbf{b}\cdot\nabla S_m=\frac{B}{D}(m-|n|q)=-\frac{B}{D}k_m .
$$

$D$ 是磁面函数， $B$ 随极向角变化，故单个谐波的 $k_\parallel$ 一般也随极向角变化，单位为 $\mathrm{m}^{-1}$。反转空间相位会改变波数符号，本文静态理想模型的频率保持不变。

### 圆柱极限与实际网格

记 $R_0$ 为大半径， $B_0$ 为参考场强。大纵横比下若 $B\simeq B_0$ 且 $D\simeq qR_0B_0$，冷等离子体单谐波满足

$$
|k_{\parallel,m}|\simeq\frac{\left|\thinspace |n|-m/q\thinspace \right|}{R_0},\qquad v_A=\frac{B_0}{\sqrt{\mu_0\rho_m}},\qquad f_m=\frac{|k_{\parallel,m}|v_A}{2\pi}.
$$

> **网格实例**　在 $q_{\min}=2.953800$ 面上， $n=6$、 $m=18$ 给出 $k_m=-0.27720$。该面 $D=10.1456\thinspace \mathrm{T\thinspace m}$， $B$ 为 1.7188 至 2.4373 T，故 $|k_{\parallel,18}|$ 为 0.04696 至 0.06659 $\mathrm{m}^{-1}$。耦合谱支一般含有多个 $m$，需要联立求解。

## 3. 从 BOUT++ 三场方程推导逐磁面方程

### 3.1 写出线性方程，区分两种压缩

先保留径向导数，写出三联图所用的理想流体方程。第 3.2 至 3.4 节用径向短波长展开找出哪些频率允许扰动集中在一个磁面附近。第 3.5 和 3.6 节恢复 SI 单位并换到 Boozer 角，得到第 1 节的方程。

#### 变量和算符

用 $x$ 标记磁面， $\tau$ 为归一化时间。 $U$ 是涡量， $\Psi$ 是磁扰动变量， $P$ 是热压扰动。 $\phi$ 和 $J_\parallel$ 分别由涡量反演和平行电流关系确定。 $\Psi$ 与平衡极向磁通 $\psi$ 含义不同， $J_\parallel$ 也与第 1 节的惯性权重 $J$ 不同。以下扰动量均用代码单位。

记 $\widehat{B}$、 $n_0$、 $\widehat{P} _ 0$、 $J_0$ 为归一化平衡场强、密度、热压和电流变量。令 $\widehat{\nabla}$ 作用于归一化空间坐标， $\widehat{\nabla} _ \parallel=\mathbf{b}\cdot\widehat{\nabla}$， $\widehat{\boldsymbol{\kappa}}=(\mathbf{b}\cdot\widehat{\nabla})\mathbf{b}$。将曲率和平流分别记作

$$
\mathcal{C} a=(\mathbf{b}\times\widehat{\boldsymbol{\kappa}})\cdot\widehat{\nabla} a,\qquad
\mathcal{E}(a,h)=(\mathbf{b}\times\widehat{\nabla} a)\cdot\widehat{\nabla} h .
$$

#### 感应、涡量和压强如何耦合

取静态轴对称平衡，保留平行电流项，采用随磁面变化的离子密度。线性化后，沿扰动磁场对一阶扰动求导产生二阶小量，故此处的平行导数沿平衡磁场。按 `elm_pb.cxx` 的符号，三条演化方程为

$$
\partial_\tau\Psi=-\widehat{B}^{-1}\widehat{\nabla} _ \parallel(\widehat{B}\phi),
$$

$$
\partial_\tau U=-\widehat{B}^2\widehat{\nabla} _ \parallel J_\parallel
+\mathcal{C} P+\widehat{B}^2\mathcal{E}(\Psi,J_0),
$$

$$
\partial_\tau P=-\mathcal{E}(\phi,\widehat{P} _ 0)-2\beta_{\rm code}\mathcal{C}\phi .
$$

写出电势反演和电流关系。 $\mathcal{R} _ 1$ 表示至多含一次扰动空间导数的项，例如密度梯度与电势梯度的点积。这里对应采用 `Niexp` 剖面的变密度分支（`constn0=false`）和演化 $\Psi$ 的分支。

$$
U=n_0\widehat{\nabla} _ \perp^2\phi+\mathcal{R} _ 1\phi,\qquad
J_\parallel=\widehat{\nabla} _ \perp^2\Psi .
$$

#### 关闭平行声波时还保留什么

`compress=false` 关掉平行速度方程及压强方程里的平行速度散度。三联图仍取 `evolve_pressure`、`include_curvature` 和 `phi_curv` 开启。电势扰动通过 $\mathcal{C}\phi$ 改变热压，热压扰动又通过 $\mathcal{C} P$ 改变涡量。这一过程无需平行速度扰动 [2]。

> **取极限的顺序**　先按第 1 节选取无耗散、无漂移、无快离子动态反馈的理想模型，再考察径向短波长。若保留电阻或有限回旋半径项，它们可能随径向波数增大而变得重要。这里推导的是理想连续谱。

### 3.2 比较各项的径向导数阶数

#### 在一个磁面附近取短径向波长

在远离磁轴和分离面的闭合磁面 $x=x_0$ 附近，令各扰动具有相同的快速径向相位。 $\widetilde{a}$ 沿径向缓慢变化，保留其完整角向依赖。记 $\Delta x$ 为包络宽度， $L_x$ 为平衡在 $x$ 坐标中的变化尺度。

$$
a=\widetilde{a}(x,\theta_B,\zeta_B)\thinspace E,\qquad
E=e^{ik_x(x-x_0)-i\widehat{\omega}\tau},\qquad
|k_x|^{-1}\ll\Delta x\ll L_x .
$$

固定 $n$ 和角向尺度，取有限频率的剪切波。 $k_x$ 乘的是归一化磁通差，法向物理波数大小为 $|k_x||\nabla x|$。它和极向谐波因子 $k_m=|n|q-m$、沿场波数 $k_{\parallel,m}$ 是三个不同的量。

$$
\partial_x a=E(ik_x\widetilde{a}+\partial_x\widetilde{a}),\qquad
\partial_x^2 a=E(-k_x^2\widetilde{a}+2ik_x\partial_x\widetilde{a}+\partial_x^2\widetilde{a}).
$$

磁场切向于磁面，故 $\mathbf{b}\cdot\widehat{\nabla} x=0$。令 $G_x=|\widehat{\nabla} x|^2$， $c_x=\mathcal{C} x$。把上式代入各算符，得到

$$
\widehat{\nabla} _ \parallel a=E\thinspace \widehat{\nabla} _ \parallel\widetilde{a},\qquad
\mathcal{C} a=E(ik_xc_x\widetilde{a}+\mathcal{C}\widetilde{a}).
$$

再看垂直拉普拉斯算符。快速相位的梯度已经垂直于磁场，所以第一次求导给出

$$
\widehat{\nabla} _ \perp a=E\left(ik_x\widetilde{a}\thinspace \widehat{\nabla} x+\widehat{\nabla} _ \perp\widetilde{a}\right).
$$

第二次求导时，只有再作用于 $E$ 才产生第二个 $ik_x$。这一项的系数是 $\widehat{\nabla} x\cdot\widehat{\nabla} x=G_x$，因而

$$
\widehat{\nabla} _ \perp^2 a=E\left[(ik_x)^2G_x\widetilde{a}+O(|k_x|)\right]
=E\left[-k_x^2G_x\widetilde{a}+O(|k_x|)\right].
$$

若有一次导数落在平衡、度量或固定宽度的包络上，至多剩一个 $k_x$。非正交坐标中，径向与角向的混合导数也只含一次快速导数。

#### 为什么平衡压强和电流梯度项可以略去

取 $\widetilde{\phi}=O(1)$。因 $\widehat{P} _ 0=\widehat{P} _ 0(x)$，平流项中可能正比于 $k_x$ 的部分恰好为零。

$$
(\mathbf{b}\times\widehat{\nabla} x)\cdot\widehat{\nabla}\widehat{P} _ 0
=\widehat{P} _ 0'(x)(\mathbf{b}\times\widehat{\nabla} x)\cdot\widehat{\nabla} x=0 .
$$

所以 $\mathcal{E}(\phi,\widehat{P} _ 0)$ 为 $O(1)$，再经一次曲率导数至多为 $O(|k_x|)$。感应方程给出 $\Psi=O(1)$，即使 $J_0$ 在面上有变化， $\mathcal{E}(\Psi,J_0)$ 也至多为 $O(|k_x|)$。两者均低于涡量方程中的 $O(k_x^2)$ 项。

> **同阶的三项**　对有限非零 $\widehat{\omega}$，一般有 $P=O(|k_x|)$， $U,J_\parallel=O(k_x^2)$。涡量的时间导数、平行电流的沿场导数和 $\mathcal{C} P$ 可以同时达到二阶。压强方程里只有一次快速导数，反馈到涡量后又多一次。

### 3.3 消去磁扰动和压强，保留径向二阶项

#### 第一步　对涡量方程再求一次时间导数

平衡静止，时间导数只作用于扰动。对第 3.1 节的涡量方程求导，并用电流定义替换 $J_\parallel$，可得

$$
\partial_\tau^2 U=-\widehat{B}^2\widehat{\nabla} _ \parallel
(\widehat{\nabla} _ \perp^2\partial_\tau\Psi)
+\mathcal{C}\partial_\tau P+\widehat{B}^2\mathcal{E}(\partial_\tau\Psi,J_0).
$$

按第 3.2 节的阶数，末项至多为一阶。用 $U\simeq n_0G_x\partial_x^2\phi$，只保留能贡献 $O(k_x^2)$ 的部分，下文以 $\simeq$ 表示这一近似。

$$
n_0G_x\partial_x^2\partial_\tau^2\phi
\simeq -\widehat{B}^2\widehat{\nabla} _ \parallel\left(G_x\partial_x^2\partial_\tau\Psi\right)
+c_x\partial_x\partial_\tau P .
$$

现在可直接代入感应方程和压强方程，无需除以频率。

#### 第二步　用感应方程得到磁张力

令 $\widehat{\Phi}=\widehat{B}\phi$。平行电流项和感应方程各有一个负号，代入后得到正号。

$$
-\widehat{B}^2\widehat{\nabla} _ \parallel(G_x\partial_x^2\partial_\tau\Psi)
=\widehat{B}^2\widehat{\nabla} _ \parallel\left[G_x\partial_x^2
\left(\widehat{B}^{-1}\widehat{\nabla} _ \parallel\widehat{\Phi}\right)\right].
$$

令 $\phi=E\widetilde{\phi}$， $w=\widehat{B}\widetilde{\phi}$。由于 $\widehat{\nabla} _ \parallel E=0$，括号内的径向导数作用于 $E(\widehat{B}^{-1}\widehat{\nabla} _ \parallel w)$。两次都作用于 $E$ 才给出二阶贡献，即

$$
(-k_x^2)E\thinspace \widehat{B}^2\widehat{\nabla} _ \parallel
\left(\frac{G_x}{\widehat{B}}\widehat{\nabla} _ \parallel w\right).
$$

$G_x/\widehat{B}$ 沿磁力线变化，必须留在外层平行导数内。若 $\partial_x$ 作用于 $q(x)$ 等系数，所得项就少一个快速导数。完整的径向导数和平行导数一般不可交换。

#### 第三步　用压强方程得到曲率恢复力

$$
c_x\partial_x\partial_\tau P\simeq -2c_x\partial_x(\beta_{\rm code}c_x\partial_x\phi)
=-2\beta_{\rm code}c_x^2\partial_x^2\phi
-2c_x\partial_x(\beta_{\rm code}c_x)\partial_x\phi .
$$

末项只有一个快速导数。第一项给出 $(-k_x^2)E(-2\beta_{\rm code}c_x^2\widetilde{\phi})$。两个 $c_x$ 分别来自压强方程和涡量方程，因此曲率方向反转不改变这一恢复力。

#### 第四步　约去共同的快速因子

左侧惯性项为 $(-k_x^2)E(-\widehat{\omega}^2 n_0G_x\widetilde{\phi})$。三项同除以 $(-k_x^2)E$，在 $x_0$ 取平衡值。以下省略振幅的波浪号，仍记 $\widehat{\Phi}=\widehat{B}\phi$，得到

$$
-\widehat{\omega}^2n_0G_x\phi=
\widehat{B}^2\widehat{\nabla} _ \parallel\left(\frac{G_x}{\widehat{B}}\widehat{\nabla} _ \parallel\widehat{\Phi}\right)
-2\beta_{\rm code}c_x^2\phi .
$$

### 3.4 为什么能逐个磁面独立求解

#### 最高阶系数决定允许的局部频率

恢复径向依赖，令 $a(x,\theta_B,\zeta_B)$ 为未分离快速相位的电势振幅。将第 3.3 节消元后的频域方程按径向导数次数排列，其结构为

$$
\mathcal{L} _ 2(x,\widehat{\omega})\thinspace \partial_x^2 a+
\mathcal{L} _ 1(x,\widehat{\omega})\thinspace \partial_x a+
\mathcal{L} _ 0(x,\widehat{\omega})\thinspace a=0 .
$$

每个 $\mathcal{L} _ j$ 只在面内求导。将各项移到等式左侧，径向二阶导数的系数作用于角向函数 $v$，得到

$$
\mathcal{L} _ 2v=-\widehat{B}^2\widehat{\nabla} _ \parallel
\left[\frac{G_x}{\widehat{B}}\widehat{\nabla} _ \parallel(\widehat{B}v)\right]
+\left(2\beta_{\rm code}c_x^2-\widehat{\omega}^2 n_0G_x\right)v .
$$

代入第 3.2 节的波包，约去 $-k_x^2$ 和快速相位。固定包络时，一次快速导数项降为 $O(1/|k_x|)$，无快速导数项降为 $O(1/k_x^2)$。再让包络收窄到 $x_0$，保持 $|k_x|\Delta x\gg1$。记该面上的电势振幅为 $v$，则

$$
\mathcal{L} _ 2(x_0,\widehat{\omega})\thinspace v=0,\qquad v\neq 0 .
$$

若 $\mathcal{L} _ 2$ 可逆，主阶只能取 $v=0$。若存在非零周期函数 $v$ 使 $\mathcal{L} _ 2v=0$，就无法由全局方程唯一解出该分量的径向二阶导数。这种退化给出理想连续谱的局部共振条件 [4]。决定频率的算符里只剩该面上的系数和沿场导数。

#### 用单谐波说明退化条件

取冷等离子体，令该面各系数不随角度变化， $\widehat{\nabla} _ \parallel v=i\widehat{k} _ \parallel v$。此时 $\mathcal{L} _ 2$ 在该谐波上退化为一个数。令 $\bar{L}$ 为参考长度， $\widehat{k} _ \parallel=\bar{L} k_\parallel$， $v_A=B/\sqrt{\mu_0\rho_m}$。用第 3.5 节的单位换算可得

$$
\mathcal{L} _ 2 v=G_x(\widehat{B}^2\widehat{k} _ \parallel^2-\widehat{\omega}^2 n_0)v,\qquad
\omega^2=k_\parallel^2 v_A^2 .
$$

固定磁面和谐波后局部频率确定。移动到相邻磁面，安全因子、磁场和密度随半径改变，频率也随之变化。存在环耦合时，标量条件变成第 4 节矩阵存在非零解的条件，仍可逐面求根。

> **离散根怎样组成连续谱**　固定 $x_0$ 和 $n$ 后，极向周期条件选出离散的 $\omega_j^2(x_0)$。让 $x_0$ 连续变化，各支扫过的频率集合构成连续谱。原网格去掉保护单元后的 512 行对这个连续参数进行采样。直接令 $\partial_x=0$ 会同时删掉刚才用来确定频率的三项。

跨磁面的低阶项和径向边界条件仍影响全局本征模及其与共振层的能量交换。这个主阶问题只定位局部谱支，不能单独给出阻尼率。

### 3.5 逐项恢复 SI 单位

#### 从模拟的归一化量回到物理量

用 $\bar{B},\bar{L},\bar{\rho}$ 表示参考场强、长度和质量密度。参考时间是 Alfvén 渡越时间 $\bar{t}=\bar{L}\sqrt{\mu_0\bar{\rho}}/\bar{B}$。在下面各式中 $\nabla$ 对物理长度求导， $x$ 是归一化极向磁通。

$$
\tau=t/\bar{t},\quad \widehat{\omega}=\omega\bar{t},\quad \widehat{B}=B/\bar{B},\quad
\widehat{\nabla}=\bar{L}\nabla,\quad n_0=\rho_m/\bar{\rho},\quad
x=\frac{\psi-\psi_{\rm axis}}{\bar{B}\bar{L}^2}.
$$

由 $\widehat{\nabla} x=\nabla\psi/(\bar{B}\bar{L})$ 和 $\widehat{\boldsymbol{\kappa}}=\bar{L}\boldsymbol{\kappa}$，其中 $\boldsymbol{\kappa}=(\mathbf{b}\cdot\nabla)\mathbf{b}$，有

$$
G_x=\frac{G}{\bar{B}^2\bar{L}^2},\qquad
c_x=(\mathbf{b}\times\widehat{\boldsymbol{\kappa}})\cdot\widehat{\nabla} x=\frac{c}{\bar{B}},\qquad
c=(\mathbf{b}\times\boldsymbol{\kappa})\cdot\nabla\psi .
$$

#### 热压闭合中的因子 2

温度以能量计， $P_i=n_iT_i$， $P_e=n_eT_e$。沿用混合模拟的热背景 $P_0=P_i+P_e$ 和 `GK_gamma`。令 $\Pi=\mu_0\Gamma P_0$，单位为 $\mathrm{T}^2$。 $\beta_{\rm code}$ 是压强方程的系数。

$$
\Gamma=\frac{P_e+7P_i/4}{P_e+P_i},\qquad
\widehat{P} _ 0=\frac{2\mu_0P_0}{\bar{B}^2},\qquad
\Gamma\widehat{P} _ 0=\frac{2\Pi}{\bar{B}^2}.
$$

$$
\beta_{\rm code}=\frac{\widehat{B}^2}{1/2+\widehat{B}^2/(\Gamma\widehat{P} _ 0)}
=\frac{\Gamma\widehat{P} _ 0}{1+\Gamma\widehat{P} _ 0/(2\widehat{B}^2)}
=\frac{2\Pi/\bar{B}^2}{1+\Pi/B^2}.
$$

#### 惯性、磁张力和热压缩具有相同的归一化因子

本征函数的整体幅度可任选。保持 $\phi$ 的幅度约定，令 $\Phi=B\phi$，则 $\widehat{\Phi}=\Phi/\bar{B}$。将第 3.3 节最后一式的三项分别换算，得到

$$
\widehat{\omega}^2 n_0G_x=\frac{\omega^2\bar{L}^2\mu_0\bar{\rho}}{\bar{B}^2}
\frac{\rho_m}{\bar{\rho}}\frac{G}{\bar{B}^2\bar{L}^2}=\frac{\omega^2\mu_0\rho_mG}{\bar{B}^4},
$$

$$
\widehat{B}^2\widehat{\nabla} _ \parallel\left(\frac{G_x}{\widehat{B}}\widehat{\nabla} _ \parallel\widehat{\Phi}\right)
=\frac{B^2\bar{L}}{\bar{B}^2}\nabla_\parallel\left(\frac{G}{B\bar{B}^2\bar{L}}\nabla_\parallel\Phi\right)
=\frac{B^2}{\bar{B}^4}\nabla_\parallel\left(\frac{G}{B}\nabla_\parallel\Phi\right),
$$

$$
2\beta_{\rm code}c_x^2=\frac{4\Pi c^2}{\bar{B}^4(1+\Pi/B^2)} .
$$

最后一项中的 4 来自压强方程中的 2 和压强归一化中的 2。三项同乘 $\bar{B}^4$，参考量全部消去。

$$
-\omega^2\mu_0\rho_m G\phi
=B^2\nabla_\parallel\left(\frac{G}{B}\nabla_\parallel\Phi\right)
-\frac{4\Pi c^2}{1+\Pi/B^2}\phi .
$$

### 3.6 换到 Boozer 角，得到单个磁面的本征方程

#### 先处理内层导数，再处理外层导数

第 2 节给出 $\nabla_\parallel=(B/D)\mathcal{D}$，其中 $D$ 是磁面函数， $\mathcal{D}=\partial_{\theta_B}+q\partial_{\zeta_B}$。选用 $\Phi=B\phi$，可把感应方程中被沿场求导的整项作为未知量。于是

$$
\frac{G}{B}\nabla_\parallel\Phi=\frac{G}{B}\frac{B}{D}\mathcal{D}\Phi
=\frac{G}{D}\mathcal{D}\Phi,\qquad
B^2\nabla_\parallel=\frac{B^3}{D}\mathcal{D} .
$$

将 $\phi$ 换成 $\Phi/B$，代回第 3.5 节的 SI 方程，保持 $G/D$ 在导数内。

$$
-\omega^2\frac{\mu_0\rho_mG}{B}\Phi
=\frac{B^3}{D}\mathcal{D}\left(\frac{G}{D}\mathcal{D}\Phi\right)
-\frac{4\Pi c^2}{B(1+\Pi/B^2)}\Phi .
$$

#### 读出磁张力、惯性和压缩的权重

等式两边同乘 $-D/B^3$，并把含 $\omega^2$ 的项写在右边。惯性和压缩原来各有一个 $1/B$，现在各有 $1/B^4$。磁张力项的外因子只剩负号。

$$
-\mathcal{D}\left(\frac{G}{D}\mathcal{D}\Phi\right)
+\frac{4\Pi Dc^2}{B^4(1+\Pi/B^2)}\Phi
=\omega^2\frac{\mu_0\rho_m DG}{B^4}\Phi .
$$

$$
H=\frac{G}{D},\qquad J=\frac{\mu_0\rho_mDG}{B^4},\qquad
N=\frac{4\Pi Dc^2}{B^4(1+\Pi/B^2)} .
$$

这三个系数与第 3.4 节的最高阶算符有如下直接关系。 $B$ 和 $D$ 在所选磁面上均为正，换元和乘法不会改变允许的频率。

$$
\frac{D\bar{B}^4}{B^3}\mathcal{L} _ 2(x_0,\widehat{\omega})\left(\frac{\Phi}{B}\right)
=-\mathcal{D}(H\mathcal{D}\Phi)+(N-\omega^2J)\Phi .
$$

程序中取 $K=2Dc/B^3$、 $L=D(\Pi+B^2)/B^4$。直接代入 $\Pi K^2/L$ 就得到上式的 $N$。因此 `bout` 需要网格的 `bxcvx` 和热压剖面。若任一曲率耦合关闭，压缩反馈消失，对应 $N=0$。

#### 固定环向模数，只剩极向周期问题

平衡与 $\zeta_B$ 无关。写 $\Phi=u(\theta_B)e^{-i|n|\zeta_B}$，定义 $\mathcal{D} _ n=\partial_{\theta_B}-i|n|q$。 $\mathcal{D}$ 作用一次得到 $e^{-i|n|\zeta_B}\mathcal{D} _ n u$，再作用于 $H\mathcal{D}\Phi$ 时也可提取相同相位。于是第 1 节方程化为

$$
-\mathcal{D} _ n(H\mathcal{D} _ n u)+Nu=\omega^2 Ju,\qquad
u(2\pi)=u(0),\quad (H\mathcal{D} _ n u)(2\pi)=(H\mathcal{D} _ n u)(0).
$$

> **周期条件施加在哪里**　这里比较的是固定 $\zeta_B$ 时相隔 $2\pi$ 的极向角。沿一条磁力线绕行一个极向周期还会前进 $2\pi q$ 的环向角，相位因而多出 $e^{-2\pi i|n|q}$。这一相移已经包含在 $\mathcal{D} _ n$ 中，无需假设磁力线闭合，也无需令 $|n|q$ 为整数。

## 4. 从逐磁面方程到谐波耦合矩阵

### 4.1 对极向周期方程作 Fourier 投影

#### 用分部积分检查磁张力的符号

对任意周期试验函数 $v$，定义内积 $\langle v,u\rangle=(2\pi)^{-1}\int_0^{2\pi}v^{\ast}u\thinspace d\theta_B$。 $q$ 在面上为实常数。对 $\partial_{\theta_B}$ 分部积分，端点项抵消。乘法项 $-i|n|q$ 取复共轭后变号，故 $\mathcal{D} _ n^\dagger=-\mathcal{D} _ n$。第 3.6 节方程给出

$$
\langle\mathcal{D} _ n v,H\mathcal{D} _ n u\rangle+\langle v,Nu\rangle
=\omega^2\langle v,Ju\rangle .
$$

取 $v=u$ 时，左侧两项分别为磁力线弯曲和热压缩贡献，均非负。在正密度的非退化闭合磁面上 $J\gt 0$。这就解释了理想问题为何给出实的非负 $\omega^2$。

#### 每个导数各贡献一个谐波因子

令 $e_m=e^{im\theta_B}$，在截断区间取连续整数 $m$。把解和试验函数都用这组周期基表示。

$$
u=\sum_j\Phi_{m_j}e_{m_j},\qquad \mathcal{D} _ n e_m=i(m-|n|q)e_m=-ik_m e_m,\qquad k_m=|n|q-m .
$$

任意极向系数 $X$ 的矩阵元取自其 Fourier 系数。令 $a=m_i-m_j$，则

$$
[X] _ {ij}=\langle e_{m_i},Xe_{m_j}\rangle
=\frac{1}{2\pi}\int_0^{2\pi}X(\theta_B)e^{-ia\theta_B}\thinspace d\theta_B=\widehat{X} _ a .
$$

取 $v=e_{m_i}$，左边第一个导数来自试验函数，须取复共轭。因此磁张力矩阵元为

$$
\langle\mathcal{D} _ n e_{m_i},H\mathcal{D} _ n e_{m_j}\rangle
=(+ik_{m_i})(-ik_{m_j})\widehat{H} _ a=k_{m_i}\widehat{H} _ a k_{m_j}.
$$

压缩和惯性均为乘法项。将每一列的贡献乘以 $\Phi_{m_j}$ 后求和，得到第 $i$ 行方程

$$
\sum_j(k_{m_i}\widehat{H} _ {m_i-m_j}k_{m_j}+\widehat{N} _ {m_i-m_j})\Phi_{m_j}
=\omega^2\sum_j\widehat{J} _ {m_i-m_j}\Phi_{m_j}.
$$

#### 写成代码中的广义本征值问题

记 $k=\mathrm{diag}(k_m)$， $A=k[H]k$、 $M=[J]$。 $\boldsymbol{\Phi}$ 是各 $\Phi_m$ 组成的列向量。允许非零解的条件等价于 $\det(A+[N]-\omega^2M)=0$，即第 3.4 节的退化条件在有限谐波空间中的表示。

$$
(k[H]k+[N])\boldsymbol{\Phi}=\omega^2[J]\boldsymbol{\Phi},\qquad
f_{\rm kHz}=\frac{\sqrt{\omega^2}}{2\pi\thinspace 10^3}.
$$

> **频隙从何而来** $H,J,N$ 的一阶极向 Fourier 分量连接 $m$ 和 $m+1$。有效耦合非零时，原来相交的谱支发生分裂。程序也保留截断带内的高阶耦合。第 6 节给出解析检验和两个实际交叉面。

### 4.2 将矩阵解代回三场方程

#### 先用冷等离子体检查量纲

取 $N=0$ 且 $H,J,B$ 不随极向角变化，矩阵对角化。利用第 2 节的平行波数，可直接核对第 3.4 节的单谐波结果。

$$
\omega_m^2=k_m^2\frac{H}{J}=\left(\frac{B}{D}k_m\right)^2\frac{B^2}{\mu_0\rho_m}
=k_{\parallel,m}^2v_A^2 .
$$

有理面 $|n|q=m$ 上相应频率为零。这是剪切支的零频极限，下面含 $1/\widehat{\omega}$ 的回代仅用于非零根。 $B/D$ 已通过 $H$ 和 $J$ 提供长度尺度，若再把矩阵中的 $k_m$ 除以 $qR_0$，就会重复计入。在一般几何中，程序保留 $B$ 的极向变化。

#### 从局部本征向量重建各场

`solver.py` 的 `_matrices` 先在每个角点计算 $N=\Pi K^2/L$，再对 $H,J,N$ 分别作 FFT 并按 $m_i-m_j$ 取矩阵元。`solve` 逐面调用 `eigh`。矩阵为厄米矩阵，非对角元可以是复数。显著负根触发报错，舍入导致的微小负根按零处理。

为检验从三场到矩阵的消元，用第 7 节网格上的各组局部频率和谐波向量做回代。由 $u=\sum_m\Phi_m e_m$ 得 $\phi=u/B$。省略共同相位，按第 3.1 和 3.2 节重建主阶振幅。

$$
\Psi=\frac{\widehat{\nabla} _ \parallel(\widehat{B}\phi)}{i\widehat{\omega}\widehat{B}},\quad
P=\frac{2\beta_{\rm code}c_x k_x}{\widehat{\omega}}\phi,\quad
U=-k_x^2n_0G_x\phi,\quad J_\parallel=-k_x^2G_x\Psi .
$$

按第 2 节在 256 点上做极向谱微分，并加上环向相位导数。将涡量方程的惯性、磁张力和压缩三项乘以第 3.6 节的共同权重 $D/B^3$，再投影到保留的 $m$ 上。记此操作为 $\mathcal{P}$，定义

$$
a=\mathcal{P}(-i\widehat{\omega} U),\qquad
b=\mathcal{P}(-\widehat{B}^2\widehat{\nabla} _ \parallel J_\parallel),\qquad
d=\mathcal{P}(ik_xc_xP).
$$

每个根的相对残差为 $\Vert a-b-d\Vert_2/(\Vert a\Vert_2+\Vert b\Vert_2+\Vert d\Vert_2)$。下表取每个 $n$ 在 512 个原始磁面和全部保留根上的最大值。末列另用角向直接求积组装矩阵，与 FFT 结果按频率排序比较。

| $n$ | $m$ 范围 | 每面根数 | 最大相对残差 | 最大频差 (kHz) |
|---:|---|---:|---:|---:|
| 4 | $-1$ 至 $33$ | 35 | $8.2\times10^{-12}$ | $1.25\times10^{-10}$ |
| 5 | $2$ 至 $38$ | 37 | $1.4\times10^{-11}$ | $1.85\times10^{-10}$ |
| 6 | $5$ 至 $43$ | 39 | $2.6\times10^{-11}$ | $1.43\times10^{-10}$ |

首组用 `bmag`、`rmag` 和参考离子密度 $10^{20}\thinspace \mathrm{m}^{-3}$， $k_x=10^3$。另改用 2 T、1 m、 $10^{19}\thinspace \mathrm{m}^{-3}$ 和 $k_x=10^5$ 复核。表中残差取两组的较大值。这项检验只核对主阶方程的消元和投影，无法衡量全局模拟中低阶项的大小。

## 5. MAS 对照与本例的频率核算

### MAS 中的对应方程

Bao 等 [2] 第 4.2 节的慢声波近似令平行速度扰动为零，同时保留非均匀磁场中 $\mathbf{E}\times\mathbf{B}$ 漂移的压缩效应，参见式 (26) 至 (28)。AEContinuum 参考 MAS 的 `alcon` 模块构造无抗磁漂移的局部矩阵。本例的压缩系数另从第 3 节的 BOUT++ 闭合得到。

在本次对照的 MAS 版本中，`runme_bao_23nf_figure12.m` 第 81、82 行先构造系数，再调用 `alcon_solver`。下表采用第 2 节的角度方向和 SI 单位。

| 计算步骤 | MAS 代码位置 | AEContinuum 中的实现 |
|---|---|---|
| 几何与热压缩 | `alcon_interface.m` 第 34 至 47 行 | `_matrices` 计算 $H,J,K,L,N$ 并作 FFT |
| 磁力线弯曲 | `alcon_solver.m` 第 105 行 | `matA` 对应 $k[H]k$ |
| 惯性与压缩 | `alcon_solver.m` 第 82、115 行 | `matB` 对应 $[J]$，`matN` 对应 $[N]$ |
| 理想剪切波根 | `alcon_solver.m` 第 135 至 140 行 | `eigh` 给出 $\omega^2$，`ssw` 对照 `saw1` |

**曲率的取法。** `ssw` 依据 MAS 的场强导数构造 $K$。本例 `bout` 直接使用 BOUT++ 网格上的曲率分量。两种模型取相同的 $L=D(\Pi+B^2)/B^4$，均先计算 $N=\Pi K^2/L$ 再投影。

$$
K_{\rm ssw}=\frac{2F}{B^3}\frac{\partial B}{\partial\theta_B},\qquad
K_{\rm bout}=\frac{2D}{B^3}\thinspace c .
$$

在自洽的静态、轴对称、各向同性理想 MHD 平衡中，两式至多相差方向符号，平方后消去。网格插值与数值求导会引入差异。MAS 的 `saw2` 可含漂移项，`Omega_tor_full` 另含平行声波。项目的 MAS 回归核对覆盖 `ssw` 和 `full`，`bout` 另按三场闭合核对。

### n = 6 的磁张力与压缩贡献

在 $q_{\min}$ 面，取 `bout` 最低根对应的同一个局部谐波向量 $\mathbf{v}$。将第 4 节矩阵方程左乘 $\mathbf{v}^\dagger$，按共同的惯性范数相除，得

$$
\omega^2=\frac{\mathbf{v}^\dagger A\mathbf{v}}{\mathbf{v}^\dagger M\mathbf{v}}
+\frac{\mathbf{v}^\dagger[N]\mathbf{v}}{\mathbf{v}^\dagger M\mathbf{v}}
=\omega_{\rm bend}^2+\omega_{\rm comp}^2 .
$$

两项分别取平方根再除以 $2\pi$，得到 48.87 和 37.22 kHz。合成频率为 $f=\sqrt{48.87^2+37.22^2}\simeq61.43$ kHz。压缩项占该根 $\omega^2$ 的 36.7%。这是同一局部本征向量的分解。令 $N=0$ 后重新求解，向量也随之改变，最低根为 48.66 kHz。

> **与模拟频率的区别**　61.43 kHz 是 $q_{\min}$ 面上的局部连续谱频率。79.42 kHz 来自全局模拟，用作水平参考线。二者的差不能解释成阻尼率。

## 6. 环形几何怎样打开频隙

### 相邻谐波为什么在半整数螺距处相遇

若只保留第 4 节矩阵的对角元，各谐波彼此独立。记下标 0 为极向平均值。因为各支共用相同的 $H_0$、 $J_0$ 和 $N_0$，相邻两支等频时必有 $k_m^2=k_{m+1}^2$。

$$
\omega_{m,\mathrm{diag}}^2=\frac{k_m^2 H_0+N_0}{J_0},\qquad |n|q=m+\frac{1}{2},\qquad k_m=-k_{m+1}=\frac{1}{2}.
$$

环形几何使系数含有一阶极向 Fourier 分量，因而耦合 $\Delta m=1$ 的谐波。椭圆度等截面整形也可引入 $\Delta m=2$ 及更高阶耦合。程序保留所选带宽内全部矩阵元。当交叉处有效耦合非零时，两支相互排斥，形成环形效应诱导的局部频隙（TAE gap）[1]。

一个可解析的检验只保留相邻两个谐波，取 $N=0$、 $H$ 为常数、 $J=J_0(1+2\epsilon\cos\theta_B)$，其中 $0\lt \epsilon\lt 1/2$。惯性矩阵的两个本征值为 $J_0(1\pm\epsilon)$。设无耦合时交叉频率为 $f_0$，则

$$
f_{\rm low}=\frac{f_0}{\sqrt{1+\epsilon}},\qquad f_{\rm high}=\frac{f_0}{\sqrt{1-\epsilon}} .
$$

### 同一个 q 值为何出现两个不同的频隙

以 DIII-D #159243 的 BOUT++ 网格为例。反剪切使 $q$ 在极小值两侧分别经过 $18.5/6$。两处的 $n=6$、 $m=18,19$ 对角谱满足相同的交叉条件，但局部场强、度量、惯性和压缩系数不同。

![n=6 反剪切平衡上两处相邻谐波交叉](figures/gap-n6.png)

*图 1　灰色虚线为仅保留对角元的两条谱线，蓝线为完整耦合后的最低两支。橙色线段标出半整数磁面上的频差。左图位于最小安全因子磁面的内侧，右图位于外侧。*

| 位置 | $\rho_{\rm tor}$ | 对角交叉频率 | 耦合下支 | 耦合上支 | 局部频差 |
|---|---:|---:|---:|---:|---:|
| 内侧 | 0.31890 | 100.45 | 81.88 | 121.40 | 39.52 |
| 外侧 | 0.55916 | 98.24 | 73.05 | 147.19 | 74.15 |

表中频率均为 kHz。`gaps.csv` 记录指定交叉面上最低两根的差值。此处的间距未必是附近的最小间距，也不能保证同一频段在其他半径上没有连续谱。

## 7. DIII-D #159243 的三个环向模数

### 同一份网格，同一种热闭合

本例使用 805 ms 的 `RSAE_d3d159243_x516_y64_psi0.02_0.65_GTC.grid.nc`。径向两端各去掉 2 层保护单元，保留 512 个闭合磁面。原始极向点数为 64，重采样至 256 点。取 $A_i=2$、`pad=12` 和 `model="bout"`。图中虚线为模拟测得的频率。

![n=4、5、6 的局部剪切 Alfvén 连续谱和模拟频率](figures/bout-continuum-n456.png)

*图 2　蓝线为连续谱，橙色虚线为给定的模拟频率。三图均用原网格的归一化环向磁通平方根作横轴，覆盖 0.16229 至 0.88919。*

网格上 $q_{\min}=2.953800$，对应 $\psi_N=0.248361$ 和 $\rho_{\rm tor}=0.447511$。在这一磁面上，三组算例的最低支分别以 $m=12,15,18$ 为主。表中第一、第二支取该面上的频率，最近交点按距该面的径向距离选取。频率单位为 kHz，距离为 $\rho_{\rm tor}$ 之差的绝对值。

| $n$ | 模拟频率 | 第一支 | 第二支 | 最近交点半径 | 距离 |
|---:|---:|---:|---:|---:|---:|
| 4 | 69.98 | 50.57 | 169.68 | 0.5681 | 0.1206 |
| 5 | 73.80 | 55.88 | 163.79 | 0.3247 | 0.1228 |
| 6 | 79.42 | 61.43 | 157.75 | 0.3254 | 0.1221 |

### 交点在什么位置

三个频率在 $q_{\min}$ 面上都位于最低两支之间，在其他磁面则分别与第一支相交 6 次。径向加密后第二支的最低频率均高于 100 kHz，原网格上第三支的最低频率均高于 210 kHz。下表列出各候选共振面的 $\rho_{\rm tor}$。

| $n$ | 内侧交点 | 外侧交点 |
|---:|---|---|
| 4 | 0.1715、0.1896、0.2729、0.3195 | 0.5681、0.5800 |
| 5 | 0.1625、0.1669、0.1882、0.2186、0.2948、0.3247 | 无 |
| 6 | 0.1706、0.1741、0.2222、0.2377、0.3124、0.3254 | 无 |

> **读图示例**　79.42 kHz 低于图 1 内侧分裂的下端 81.88 kHz，因此在下支峰值两旁分别出现交点，约为 0.3124 和 0.3254。外侧分裂处的两支为 73.05 和 147.19 kHz，79.42 kHz 则位于两者之间。

## 8. 如何判断连续谱阻尼

### 交点只给出频率匹配条件

在统一的等离子体参考系内，若全局模实频率 $f_{\rm mode}$ 与某一局部谱支 $f_j$ 在磁面 $s_{\ast}$ 相等，该磁面就是候选共振面。以下用 $s=\psi_N$ 标记磁面， $s_{\min}$ 为 $q$ 最小处。

$$
f_j(s_{\ast})=f_{\rm mode},\qquad \Delta\rho=\left|\rho_{\rm tor}(s_{\ast})-\rho_{\rm tor}(s_{\min})\right|.
$$

连续谱共振可将全局振荡的能量传向局部小尺度。实际传能还取决于全局模在该处的幅度、与局部谐波的投影、谱支斜率以及共振层的连接条件 [2, 3]。本程序只计算保守局部问题的实频率，未计算跨磁面的能流。

三个算例的最近交点距 $q_{\min}$ 面均约 0.12。 $n=4$ 的最近交点在外侧， $n=5,6$ 的在内侧。 $q_{\min}$ 面只是几何参照，实际模峰和模宽可能随 $n$ 改变。交点数相同也不意味着阻尼相同。

> **本例结论**　三个模式都存在候选共振面。仅凭这三张谱图，无法将 $n=6$ 的增长率下降归因于更强的连续谱阻尼，也无法排除快离子驱动变化或数值耗散的影响。

### 物理开关对判读的影响

固定 $n=6$、网格、惯性、谐波范围和试探频率 79.42 kHz，只改变压缩模型。下表列出 $q_{\min}$ 面上的局部频率和全区间内的交点数。

| 模型 | 第一支 (kHz) | 第二支 (kHz) | 79.42 kHz 交点数 |
|---|---:|---:|---:|
| `bout`，网格曲率 | 61.43 | 157.75 | 6 |
| `cold`，关闭热压缩 | 48.66 | 152.68 | 0 |

冷模型经径向加密后，第一支最高约 70.44 kHz，第二支最低约 88.08 kHz。固定试探频率落在两者之间。此对照说明热压缩可以改变交点条件。若在全局模拟中切换闭合，模频和径向结构也可能随之变化。

### 怎样进一步检验增长率变化

**空间重叠。** 用同一次模拟线性阶段的复谐波，核对共振面附近的振幅、径向相位和极化。对 $n=6$ 可先查 0.3124 和 0.3254 附近。最内侧两根相距约 0.00353，小于当地一个径向网格间距，模拟未必能分开这两层。

**能量与收敛。** 在一致的时间窗内分别比较快离子做功、波能变化、共振区能流和显式耗散。改变径向分辨率及耗散参数，检查局部小尺度和净增长率是否收敛。需要定量阻尼率时，应结合共振层处理的全局计算 [3]。

## 9. 输入约定与算例复现

### 用同一份网格读取几何和热背景

`bout` 模型要求 BOUT++ 闭合芯部网格。每行覆盖一个极向周期，不重复端点。下表给出本例采用的变量和单位。程序对密度、温度等磁面函数检查极向一致性。

| 网格变量 | 含义与单位 | 在计算中的作用 |
|---|---|---|
| `Rxy`、`Bpxy`、`Btxy` | 大半径 (m)，极向和环向场 (T) | 计算 $G$、 $F$ 和 $B$ |
| `hthe`、`dy`、`ShiftAngle` | 弧长因子、角步长、累计扭转角 | 沿极向积分并求安全因子 |
| `psixy`、`psi_tor` | 极向磁通与已归一化环向磁通 | 确定两个径向坐标 |
| `Niexp`、`Neexp` | 离子和电子数密度 ($\mathrm{m}^{-3}$) | 离子惯性与两个热分压 |
| `Tiexp`、`Teexp` | 本例温度以 J 给出 | 与对应密度相乘得到 Pa |
| `bxcvx` | 曲率向量的径向逆变分量 (T) | 给出第 3.5 节中的 $c$ |

原网格的 `bxcvx` 没有单位标签。这里依据模拟代码中该分量除以参考磁场的归一化约定按 T 使用。磁通基准取自 `psi_tor` 的 EFIT 元数据。不能直接将网格文件名中的区间当作全局 $\psi_N$ 范围。

本例假设三组模拟采用同一热背景、曲率与 `GK_gamma` 闭合。网格不含完整运行开关，需对照各次模拟的输入文件。若采用常数 $\Gamma$，`bout` 的 `--gamma` 作用于 $P_i+P_e$。若另用 EFIT 或 DESC 的 G-EQDSK，须另给密度。`ssw` 与 `full` 的 `--gamma` 作用于平衡压强，其中可能含快离子贡献。

### 复现谱图和交点

将第 7 节的网格放入 `grid_file/`。仓库不含原始网格。在项目根目录运行下列命令，分别生成三联图和 $n=6$ 的全谱与频隙表。

~~~bash
python -m validation.gtc_n456
python -m aecontinuum grid_file/RSAE_d3d159243_x516_y64_psi0.02_0.65_GTC.grid.nc \
  -n 6 --model bout --mass 2 --mxg 2 --ntheta 256 --pad 12 \
  --x rho_tor --fmax 200 -o results/bout_n6
~~~

以下代码打印三组频率的交点半径和谱支序号。`crossings` 的第一个返回量是 $\psi_N$，需要通过 `radius` 换算成图中的横坐标。

~~~python
from aecontinuum import from_bout, solve, LowBranches
from validation.gtc_n456 import GRID, CASES

g = from_bout(GRID, mxg=2, ntheta=256)
for n, f in CASES:
    r = solve(g, n, model="bout", mass=2, pad=12)
    scan = LowBranches(r, max_pitch_step=0.0125)
    print(n, [(round(float(scan.radius(s)), 4), j) for s, j in scan.crossings(f)])
~~~

也可运行 `notebooks/continuum_n456.ipynb` 复现三联图。没有实验网格时，可按[项目首页](../README.md)生成合成圆截面网格，检查 `cold` 的几何耦合。该示例缺少 `bout` 要求的热剖面和曲率。

## 10. 数值核对与模型边界

### 加入平行声波会改变什么

可选的 `full` 模型在剪切变量之外引入声学变量 $x$。记 $Q=\mu_0\rho_m$、 $C=(-[K],k)$，其中 $K$ 采用 `ssw` 的场强导数形式。用辅助压强变量 $p$ 满足 $[L]p=kx-[K]\boldsymbol{\Phi}$，可将程序的厄米广义本征问题等价写为

$$
A\boldsymbol{\Phi}-\Pi[K]p=\omega^2 M\boldsymbol{\Phi},\qquad \Pi k p=\omega^2 QD\thinspace x .
$$

实现通过线性求解消去 $p$，压缩矩阵为 $\Pi C^\dagger [L]^{-1}C$。若保留 $N_m$ 个谐波，`full` 求出 $2N_m$ 个根。其 `shear_fraction` 表示剪切通道占总惯性范数的比例。`full` 不使用只适合两条低频剪切支的 `LowBranches` 或相邻频隙表。与 MAS 的对照见[局部方程和数值核对](../validation/README.md)。

### 频率排序与分辨率

**谐波截断。** 自动选取从 $\lfloor\min(|n|q)\rfloor-d$ 到 $\lceil\max(|n|q)\rceil+d$ 的整数， $d$ 为 `pad`。防止 Fourier 系数索引重叠需满足 $N_\theta\gt 2(m_{\max}-m_{\min})$。 $n=6$ 时本例保留 $m=5,\ldots,43$，共 39 个剪切根。

**频率标签。** 在 `continuum.npz` 中，`freq_kHz` 每行按频率升序排列。`dominant_m` 给出剪切变量中幅值最大的谐波，混合区可能换标。只有 `diagonal_kHz` 的列才固定对应输入的 $m$。`--fmax` 仅限制绘图范围。

**径向加密。** `LowBranches` 先插值 $|n|q$，在邻近磁面上用目标螺距重新求解最低两支，再插值频率并求根。`local_gaps` 在半整数螺距上使用同一方法。插值可以减少排序造成的误差，无法补回原网格缺少的径向信息。

**矩阵核对。** 第 4.2 节的独立求积使用 256 个角点。令 $V_{aj}=e^{im_j\theta_a}$， $W_{aj}=-ik_{m_j}V_{aj}$，以 $W^\dagger\mathrm{diag}(H)W/256$ 计算 $A$，以 $V$ 同理计算 $[N]$ 和 $M$。两种方法使用同一网格和闭合。三个 $n$ 在 512 个磁面上的全部频率与 FFT 组装结果相差小于 $2\times10^{-10}$ kHz。

**分辨率核对。** 将 $n=6$ 的 `ntheta` 从 256 提到 512、`pad` 从 12 提到 16，512 个原始磁面上最低两支的最大绝对变化约为 0.0041 kHz。把螺距加密步长从 0.0125 减半后，六个交点在保留四位小数时一致。这只检验给定输入的数值收敛性。

### 参考文献与实现依据

[1] C. Z. Cheng and M. S. Chance. Low-n shear Alfvén spectra in axisymmetric toroidal plasmas. Physics of Fluids 29, 3695–3701 (1986). [DOI 10.1063/1.865801](https://doi.org/10.1063/1.865801)

[2] J. Bao et al. MAS: a versatile Landau-fluid eigenvalue code for plasma stability analysis in general geometry. Nuclear Fusion 63, 076021 (2023). [DOI 10.1088/1741-4326/acd1a0](https://doi.org/10.1088/1741-4326/acd1a0)　参见第 3.1、4.1、4.2 和 6.1 节及图 11、12。

[3] H. L. Berk, J. W. Van Dam, Z. Guo and D. M. Lindberg. Continuum damping of low-n toroidicity-induced shear Alfvén eigenmodes. Physics of Fluids B 4, 1806–1835 (1992). [DOI 10.1063/1.860455](https://doi.org/10.1063/1.860455)

[4] G. W. Bowden and M. J. Hole. A singular finite element technique for calculating continuum damping of Alfvén eigenmodes. Physics of Plasmas 22, 022116 (2015). [DOI 10.1063/1.4907792](https://doi.org/10.1063/1.4907792)　参见[预印本](https://arxiv.org/abs/1411.7111)式 (2)、(8) 和第 3 节的径向退化条件。

BOUT++ hybrid 的 `elm_pb.cxx` 第 3498 至 3501、3547、4454 行给出热闭合，第 4926 至 4937、4965 至 4967 行给出电势和电流关系。第 5122、5186、5191、5215、5370、5381 和 5417 至 5423 行给出三场演化与平行声波开关。本项目的[网格读取](../aecontinuum/bout.py)、[压强闭合](../aecontinuum/profiles.py)、[矩阵组装](../aecontinuum/solver.py)与[共振面搜索](../aecontinuum/resonance.py)可分别核查。
