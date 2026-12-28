# AEContinuum

AEContinuum 用 Python 计算并绘制托卡马克闭合磁面上的局部 Alfvén 连续谱。输入是环向模数 $n$ 和 BOUT++ NetCDF 网格，或 EFIT / DESC 的 G-EQDSK 平衡及密度剖面。程序在每个磁面上耦合不同的极向谐波 $m$，可用同一矩阵的对角近似对照环形效应与截面整形产生的频隙。

程序可直接读取网格或平衡文件，无需编译 BOUT++ 或安装 DESC。它只求局部连续谱，不求解全局本征频率、增长率、阻尼率或径向模结构。模拟频率与连续谱的交点可用于定位候选共振面，单凭交点无法判断增长率降低的原因。

[物理模型说明](physics-model.md) · [MAS 频率对比](#与-mas-的连续谱对比) · [数值核对与收敛性](validation/README.md)

## 快速开始

在仓库根目录使用 Python 3.10 或更高版本运行下列命令。示例使用合成圆截面网格，不需要实验数据。

~~~bash
python -m pip install -r requirements.txt
python examples/circular_grid.py
python -m aecontinuum results/circular.grid.nc -n 6 --model cold --color-m -o results/demo
python -m unittest discover -s tests -v
~~~

打开 `results/demo/spectrum.png` 查看连续谱和 $m=14,15$ 的耦合分裂。`results/demo/gaps.csv` 给出局部频隙位置和宽度。示例只检验几何、求解和绘图流程，不代表满足力平衡的实验放电。再次运行求解器可直接沿用已生成的网格。实验输入与计算结果保存在本地。缺少 DIII-D 算例文件时，测试套件会跳过相应的回归测试。

## 用 BOUT++ hybrid 网格计算

若模拟保留测地曲率压缩并关闭平行声波，请显式选择 `--model bout`。`--mxg 2` 表示在每个径向边界去掉两层保护单元，应按实际网格设置。下例从同一份模拟网格读取磁平衡、温度、密度和曲率。

~~~bash
python -m aecontinuum your.grid.nc -n 6 --mxg 2 --model bout --pad 12 \
  --color-m --fmax 200 -o results/bout_n6
~~~

可在 Python 中搜索给定频率和最低两支的交点。示例频率单位为 kHz。返回值为归一化极向磁通和从 1 开始的频率排序序号。检查更高频率时请先查看第三支是否进入该频段。

~~~python
from aecontinuum import LowBranches, from_bout, solve

g = from_bout("your.grid.nc", mxg=2)
r = solve(g, n=6, model="bout", mass=2, pad=12)
scan = LowBranches(r)
for psi_n, rank in scan.crossings(79.42):
    print(psi_n, rank)
~~~

若要复现 DIII-D #159243 的三个并排子图，请将原网格放在 `grid_file/RSAE_d3d159243_x516_y64_psi0.02_0.65_GTC.grid.nc`，然后运行 `python -m validation.gtc_n456`。结果写入 `results/bout_gtc_n456/`。图中 $n=4,5,6$ 的水平参考线分别为 69.98、73.8、79.42 kHz，来自模拟测得的模式频率。此图不需要存档模结构。

也可以打开 [Jupyter Notebook 三联图](notebooks/continuum_n456.ipynb) 查看已保存的图。用同一份网格运行全部单元即可复算。第一节可调整模拟频率、求解参数和绘图上限，设置 `EXPORT = True` 可将 PNG、PDF 和 SVG 导出到 `results/bout_gtc_n456/notebook/`。

### 网格变量和单位

- 支持 NetCDF3 和 NetCDF4/HDF5 的未打包数值场。几何用 SI 单位。需要 `Rxy、Bpxy、psixy`，以及 `Btxy` 或 `Bxy`。优先用 `hthe × dy` 作弧长元，缺少时使用 `Rxy、Zxy` 的周期样条。二维变量支持 `(x,y)` 和有维名的 `(y,x)`。每一行应恰好覆盖一个极向周期，无重复终点。
- 从 `ShiftAngle` 的绝对值除以 $2\pi$ 取 $q$，也支持 `q`、`qpsi` 或几何线积分。ShiftAngle 须为未折回的弧度。只选闭合芯部，可用 `--psi 0.05 0.65` 截取范围。默认读取网格内的 MXG 或 mxg，缺失时保留所有径向行。双零点多区网格需先提取连续的周期芯部。程序不处理开放场线、磁轴和分离面本身。
- `psi_tor` 或 `Niexp/Neexp` 上附带的全局 EFIT 磁通上下限优先于网格 `psi_axis/psi_bndry`。局部网格文件名中的范围可能与全局磁通坐标不同。可用 `--flux-limits SIMAG SIBRY` 明确指定与 `psixy` 同单位的基准。手动更换基准时禁用原环向坐标。缺少可信环向磁通时横轴自动使用 $\psi_N$，不把截断区间强行归一到 0–1。
- BOUT-PIC 默认读 `Niexp、Neexp`（ $\mathrm{m}^{-3}$）和 `Tiexp、Teexp`（J 或 Pa m³，也识别标为 eV、keV 的温度）。离子惯性用 `Niexp`。若普通网格只有归一化密度，须告知物理单位，例如 `--density-var Ni0 --density-scale 1e20` 仅适用于每单位确实代表 $10^{20}\thinspace \mathrm{m}^{-3}$ 的网格。除 `bout` 外，其他模型也可指定外部剖面或均匀密度。

## 用 EFIT 或 DESC 的 G-EQDSK 计算

磁通单位须为 Wb/rad， $F=RB_\phi$ 的单位为 T m，压强单位为 Pa。G-EQDSK 没有粒子数密度。请提供 CSV 热剖面或均匀离子数密度。将下面的文件名换成自己的输入。

~~~bash
python -m aecontinuum equilibrium.geqdsk -n 4 --profile profiles.csv \
  --model ssw --color-m --fmax 180 -o results/ssw_n4
python -m aecontinuum equilibrium.geqdsk -n 5 --density 3e19 --mass 2 \
  --model cold --psi 0.02 0.90 --x psi_n -o results/cold_n5
~~~

`--mass` 按质子质量计，默认 2。外部 CSV 的 `psi_n` 必须严格递增并覆盖计算区间，程序采用 PCHIP 插值，不外推。

| 需要的物理量 | CSV 表头 |
|---|---|
| 离子数密度 | `psi_n,ni_m3` |
| 热离子、电子分压 | `psi_n,ni_m3,ne_m3,Ti_eV,Te_eV` |
| 已算好的有效压强 $\Gamma P$，单位 Pa | `psi_n,ni_m3,gamma_p_Pa` |

## 模型与结果

### 三联图的物理方程

`model="bout"` 对 BOUT++ 三场简化 MHD 方程取线性、理想、径向短波长极限。给定 $n$，在每个闭合磁面上独立求解周期本征问题

$$
-\mathcal{D}(H\mathcal{D}\Phi)+N\Phi=\omega^2J\Phi,\qquad
\mathcal{D}=\partial_{\theta_B}+q\partial_{\zeta_B}.
$$

其中 $H$ 描述磁力线弯曲， $N$ 描述测地曲率压缩， $J$ 是惯性权重。沿极向作 Fourier 投影，得到代码实际求解的广义本征方程

$$
(k[H]k+[N])\boldsymbol{\Phi}=\omega^2[J]\boldsymbol{\Phi},\qquad
f_{\rm kHz}=\frac{\sqrt{\omega^2}}{2\pi\thinspace 10^3}.
$$

这里 $k=\mathrm{diag}(|n|q-m)$， $[U] _ {ij}=\widehat{U} _ {m_i-m_j}$。非对角元耦合不同的 $m$，可在谱线交叉处打开频隙。平行声波已关闭，热压缩仍由网格 `bxcvx` 和 $\Gamma P=P_e+7P_i/4$ 给出。模拟频率只用于对照。对相位 $m\theta_B-|n|\zeta_B$，实际平行波数为 $k_{\parallel,m}=(m-|n|q)B/D$，单位为 $\mathrm{m}^{-1}$。

[物理模型说明](physics-model.md) 第 1 至 5 节从 BOUT++ 三场方程推导逐磁面方程，说明平行波数 $k_\parallel$ 的计算和单位，并给出 $n=6$ 最低频分支的磁张力与热压缩贡献。

### 模型选项

| 选项 | 适用情况 |
|---|---|
| `--model cold` | 冷等离子体剪切 Alfvén 谱，保留环形与截面整形耦合，忽略热压缩项。有理面上相应分支可以降到零 |
| `--model bout` | BOUT++ hybrid 三场模型，使用网格曲率 `bxcvx`（单位 T）和热剖面，保留测地压缩，关闭平行声波 |
| `--model ssw` | 理想慢声波近似，保留测地曲率压缩修正，适合查看 RSAE 附近的 Alfvén 分支 |
| `--model full` | 理想 MHD 剪切波与声波的耦合谱。背景灰点显示所有根，点的大小和透明度表示剪切分量 |
| `--model auto` | 默认。存在热剖面或给定有效压强时使用 ssw，否则使用 cold |

给定离子和电子密度、温度后，默认采用 BOUT-PIC 的 `GK_gamma` 闭合， $\Gamma P=P_e+7P_i/4$。显式指定 `--gamma` 时，`bout` 使用 $\Gamma(P_i+P_e)$，`ssw` 和 `full` 使用 $\Gamma$ 乘平衡总压强，后者可能包含快离子贡献。各模型均无旋转、多普勒频移、抗磁漂移、FLR、Landau 闭合、耗散或快离子动力学。`full` 指局部理想 MHD 连续谱。

- `--fmax 180` 只裁剪显示范围。`--x rho_tor`、`--x rho_pol`、`--x psi_n` 分别对应 $\sqrt{\Phi_N}$、 $\sqrt{\psi_N}$、 $\psi_N$。`--color-m` 按剪切变量的最大 Fourier 分量着色。强混合时主导谐波可以切换，颜色不能代表单个谐波的纯模。
- `--m 9 25` 选择包含端点的极向谐波区间。默认围绕整个 $|nq|$ 范围向两端各扩展 8 阶。`--pad 14` 和 `--ntheta 512` 可用于复查截断。按本文的相位约定，有理面满足 $m=|nq|$。静态理想模型中 $n$ 与 $-n$ 给出相同频率。
- G-EQDSK 默认在 $0.01\le\psi_N\le0.98$ 上用 513 个均匀基点，额外加入 $q$ 极值面及 $|nq|$ 为整数和半整数的面。`--uniform --nr 513` 只保留均匀基点。BOUT++ 保留原径向行。增加 `--ntheta` 无法恢复输入网格已丢失的几何细节。

用 `python -m aecontinuum -h` 查看所有参数。省略 `-o` 时输出到 `results/` 下以输入文件、模数和模型命名的目录。重复使用同一输出目录会覆盖同名文件。每次运行会保存 PNG、SVG、运行参数 `run.json` 和 NumPy 数组 `continuum.npz`。`freq_kHz` 的行对应磁面，列按频率升序排列，`dominant_m` 和 `shear_fraction` 与其同形。`diagonal_kHz` 的列才对应固定的 `m`。对于 full，该数组为空，保留全部 $2N_m$ 个根，避免在声波混合区硬分支。`--csv` 另存分支长表。

`gaps.csv` 在 cold、ssw 和 bout 下生成，列出 $|nq|=m+1/2$ 的孤立交点及局部最低两支的间距。矩阵同时包含更高阶几何耦合。该表没有将所有高阶 gap 分类。若交点位于两网格行之间，先固定交叉处的 $|nq|-m'$，再插值相邻磁面上重新求解的频率，以免无耦合情况下产生虚假分裂。

## 与 MAS 的连续谱对比

对 DIII-D #159243 放电 805 ms 时的 $n=4$ 连续谱，[MAS](https://doi.org/10.1088/1741-4326/acd1a0) 参考计算中 $|q|$ 最小的采样磁面位于 $\psi_N=0.24745$。在该面上，慢声波近似（`ssw`）下的最低支频率为 **50.657 kHz**。AEContinuum 采用相同的热剖面，分别读入 DESC 和 EFIT 平衡，得到 **50.698 kHz** 和 **50.705 kHz**。

[对比脚本](validation/compare_mas.py)采用 $m=9,\ldots,25$，在参考谱的 129 个磁面上逐面计算。对每个模型，将两组频率分别按升序排列，再按序号配对，只保留 MAS 参考频率低于 180 kHz 的频率对。下表给出绝对频差的统计量，单位为 kHz。

| AEContinuum 平衡 | 模型 | 配对数 | 中位数 | 95% 分位数 | 最大值 |
|---|---|---:|---:|---:|---:|
| DESC 513 × 513 | `ssw` | 258 | 0.08190 | 0.22971 | 0.75924 |
| EFIT 129 × 129 | `ssw` | 258 | 0.05638 | 0.09824 | 0.10869 |
| DESC 513 × 513 | `full` | 2451 | 0.00634 | 0.10069 | 0.75013 |
| EFIT 129 × 129 | `full` | 2451 | 0.00360 | 0.05971 | 0.10907 |

`full` 的统计包含剪切波和声波两类根。两份平衡与参考谱的 $|q|$ 最大绝对差分别为 0.002833 和 0.000186，因此频差也包含平衡差异的影响。BOUT++ 三联图采用 `bout` 模型，未纳入这组对比。仓库只提供对比脚本和统计结果，复算需自备平衡、热剖面和参考谱。

## 作为 Python 组件复用

~~~python
from aecontinuum import from_gfile, from_bout, solve, local_gaps
from aecontinuum.plot import plot

g = from_gfile("equilibrium.geqdsk", resonant_n=4)
r = solve(g, n=4, profile="profiles.csv", model="ssw")
print([row for row in local_gaps(r) if row["m"] == 12])
fig = plot(r, x="rho_tor", fmax=180, color_m=True)
fig.savefig("continuum_n4.png", dpi=200)

# 若网格已经带有 BOUT-PIC 热背景，可直接改用
# g = from_bout("your.grid.nc", mxg=2)
# r = solve(g, n=4, model="bout")
~~~

[局部方程与收敛性检验](validation/README.md) · [输入几何](aecontinuum/geometry.py) · [BOUT++ 读取](aecontinuum/bout.py) · [矩阵求解](aecontinuum/solver.py) · [绘图](aecontinuum/plot.py)
