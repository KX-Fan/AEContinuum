# AEContinuum

AEContinuum 用 Python 计算并绘制托卡马克闭合磁面上的局部 Alfvén 连续谱。输入是环向模数 $n$ 和 BOUT++ NetCDF 网格，或 EFIT / DESC 的 G-EQDSK 平衡及密度剖面。程序在每个磁面上耦合不同的极向谐波 $m$，可用同一矩阵的对角近似对照环形效应与截面整形产生的频隙。

程序可以独立运行，无需编译 BOUT++，也无需安装 MAS、MATLAB 或 DESC。它只求局部连续谱，不求解全局本征频率、增长率、阻尼率或径向模结构。模拟频率与连续谱的交点可用于定位候选共振面，单凭交点无法判断增长率降低的原因。

## 快速开始

在仓库根目录使用 Python 3.10 或更高版本运行下列命令。示例使用合成圆截面网格，不需要实验数据。

~~~bash
python -m pip install -r requirements.txt
python examples/circular_grid.py
python -m aecontinuum results/circular.grid.nc -n 6 --model cold --color-m -o results/demo
python -m unittest discover -s tests -v
~~~

打开 `results/demo/spectrum.png` 查看连续谱和 $m=14,15$ 的耦合分裂。`results/demo/gaps.csv` 给出局部频隙位置和宽度。示例只检验几何、求解和绘图流程，不代表满足力平衡的实验放电。再次运行求解器可直接沿用已生成的网格。输入文件、结果目录以及两项回归测试所用的 DIII-D 和 MAS 数据均由使用者在本地管理。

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

### 网格变量和单位

- 支持 NetCDF3 和 NetCDF4/HDF5 的未打包数值场。几何用 SI 单位。需要 `Rxy、Bpxy、psixy`，以及 `Btxy` 或 `Bxy`。优先用 `hthe × dy` 作弧长元，缺少时使用 `Rxy、Zxy` 的周期样条。二维变量支持 `(x,y)` 和有维名的 `(y,x)`。每一行应恰好覆盖一个极向周期，无重复终点。
- 从 `ShiftAngle` 的绝对值除以 $2\pi$ 取 $q$，也支持 `q`、`qpsi` 或几何线积分。ShiftAngle 须为未折回的弧度。只选闭合芯部，可用 `--psi 0.05 0.65` 截取范围。默认读取网格内的 MXG 或 mxg，缺失时保留所有径向行。双零点多区网格需先提取连续的周期芯部。程序不处理开放场线、磁轴和分离面本身。
- `psi_tor` 或 `Niexp/Neexp` 上附带的全局 EFIT 磁通上下限优先于网格 `psi_axis/psi_bndry`。局部网格文件名中的范围可能与全局磁通坐标不同。可用 `--flux-limits SIMAG SIBRY` 明确指定与 `psixy` 同单位的基准。手动更换基准时禁用原环向坐标。缺少可信环向磁通时横轴自动使用 $\psi_N$，不把截断区间强行归一到 0–1。
- BOUT-PIC 默认读 `Niexp、Neexp`（$\mathrm{m}^{-3}$）和 `Tiexp、Teexp`（J 或 Pa m³，也识别标为 eV、keV 的温度）。离子惯性用 `Niexp`。若普通网格只有归一化密度，须告知物理单位，例如 `--density-var Ni0 --density-scale 1e20` 仅适用于每单位确实代表 $10^{20}\,\mathrm{m}^{-3}$ 的网格。除 `bout` 外，其他模型也可指定外部剖面或均匀密度。

## 用 EFIT 或 DESC 的 G-EQDSK 计算

磁通单位须为 Wb/rad，$F=RB_\phi$ 的单位为 T m，压强单位为 Pa。G-EQDSK 没有粒子数密度。请提供 CSV 热剖面或均匀离子数密度。将下面的文件名换成自己的输入。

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

| 选项 | 适用情况 |
|---|---|
| `--model cold` | 冷等离子体剪切 Alfvén 谱，保留环形与截面整形耦合，忽略热压缩项。有理面上相应分支可以降到零 |
| `--model bout` | BOUT++ hybrid 三场模型，使用网格曲率 `bxcvx`（单位 T）和热剖面，保留测地压缩，关闭平行声波 |
| `--model ssw` | 理想慢声波近似，保留测地曲率压缩修正，适合查看 RSAE 附近的 Alfvén 分支 |
| `--model full` | 理想 MHD 剪切波与声波的耦合谱，对应 Bao 等文中图 11 的物理层次。背景灰点显示所有根，点的大小和透明度表示剪切分量 |
| `--model auto` | 默认。存在热剖面或给定有效压强时使用 ssw，否则使用 cold |

热剖面给出 $\Gamma P=P_e+7P_i/4$，与该 MAS 算例及 BOUT-PIC 的 GK_gamma 形式一致。显式指定 `--gamma` 时，`bout` 使用 $\Gamma(P_i+P_e)$，`ssw` 和 `full` 使用 $\Gamma$ 乘平衡总压强，后者可能包含快离子贡献。各模型均无旋转、多普勒频移、抗磁漂移、FLR、Landau 闭合、耗散或快离子动力学。`full` 指局部理想 MHD 连续谱。

- `--fmax 180` 只裁剪显示范围。`--x rho_tor`、`--x rho_pol`、`--x psi_n` 分别对应 $\sqrt{\Phi_N}$、$\sqrt{\psi_N}$、$\psi_N$。`--color-m` 按剪切变量的最大 Fourier 分量着色。强混合时主导谐波可以切换，颜色不能代表单个谐波的纯模。
- `--m 9 25` 选择包含端点的极向谐波区间。默认围绕整个 $|nq|$ 范围向两端各扩展 8 阶。`--pad 14` 和 `--ntheta 512` 可用于复查截断。取 $m$ 的符号使共振满足 $m=|nq|$，本例 MAS 的 $-25\ldots-9$ 对应这里的 $9\ldots25$。静态理想模型中 $n$ 与 $-n$ 给出相同频率。
- G-EQDSK 默认在 $0.01\le\psi_N\le0.98$ 上用 513 个均匀基点，额外加入 $q$ 极值面及 $|nq|$ 为整数和半整数的面。`--uniform --nr 513` 只保留均匀基点。BOUT++ 保留原径向行。增加 `--ntheta` 无法恢复输入网格已丢失的几何细节。

用 `python -m aecontinuum -h` 查看所有参数。省略 `-o` 时输出到 `results/` 下以输入文件、模数和模型命名的目录。重复使用同一输出目录会覆盖同名文件。每次运行会保存 PNG、SVG、运行参数 `run.json` 和 NumPy 数组 `continuum.npz`。`freq_kHz` 的行对应磁面，列按频率升序排列，`dominant_m` 和 `shear_fraction` 与其同形。`diagonal_kHz` 的列才对应固定的 `m`。对于 full，该数组为空，保留全部 $2N_m$ 个根，避免在声波混合区硬分支。`--csv` 另存分支长表。

`gaps.csv` 在 cold、ssw 和 bout 下生成，列出 $|nq|=m+1/2$ 的孤立交点及局部最低两支的间距。矩阵同时包含更高阶几何耦合。该表没有将所有高阶 gap 分类。若交点位于两网格行之间，先固定交叉处的 $|nq|-m'$，再插值相邻磁面上重新求解的频率，以免无耦合情况下产生虚假分裂。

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

[方程、MAS 对照与收敛性](validation/README.md) · [输入几何](aecontinuum/geometry.py) · [BOUT++ 读取](aecontinuum/bout.py) · [矩阵求解](aecontinuum/solver.py) · [绘图](aecontinuum/plot.py)
