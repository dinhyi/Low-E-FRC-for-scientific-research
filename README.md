# 静态纯氢 FRC 的三维 WarpX 基准模型

**当前版本为 v4.0.0。** 日常试验从 [低拉长比 FRC 实验平台](v4/PLATFORM.md) 开始。Hill 80³ 用于快速比较，Hill 112³ 用于检查较小的背景变化。两套基准的初始拉长比均为 1，已有结果可直接复用。完整分析见 [四次方位扰动的来源](v4/REPORT.md)、[实际算例清单](v4/RUNS.md) 和 [文件结构与复核方法](v4/README.md)。

| 研究阶段 | 入口 | 三维数据位置 |
|---|---|---|
| 最初的球形 Hill 模型 | [解析基准和试跑](RESULTS.md) | `runs/` |
| v1.0.0　第一轮平衡修正与两个模的独立试验 | [第一轮报告](study/REPORT.md) | `study/runs/` |
| v2.0.0　粒子数、分离面及动理学初态 | [第二轮报告](v2/REPORT.md) | `v2/runs/` |
| v3.0.0　平滑分离面与第二版高分辨率基准 | [第三轮报告](v3/REPORT.md) | `v3/runs/` |
| v4.0.0　静态平衡选型和四次方位扰动 | [平台使用说明](v4/PLATFORM.md) · [第四轮报告](v4/REPORT.md) | `v4/runs/` |

本目录的 Git 记录包含程序、报告、图和小型汇总表。原始三维场只保存在上述本地数据目录，切换 Git 版本无法恢复删除的原始场。

## 以下为第一轮和解析基准的原始说明

**研究进展**　请先看 [离散平衡、收敛性与两种扰动的对照研究](study/REPORT.md) 和 [新版运行方式](study/README.md)。研究版用 Python 在第 0 步前加载修正后的质子权重和交错场，不能只运行其中的 inputs。下文记录原始解析模型及其独立输入，用于复核早期结果。

这里直接从一个已经形成的场反向位形（FRC）开始。目标是先得到短而宽的平衡态，量出三维计算自行产生的漂移和噪声，再判断后续施加的小扰动是否增长。没有反场形成脉冲、发射活塞、缩径输运、初始离子旋转或人为三维扰动。静态指连续方程中的初始平衡。启动后，粒子、电场和磁场都由 WarpX 推进。

**从 [默认 WarpX 输入](runs/reference64/inputs) 和 [试跑结果](RESULTS.md) 开始。** 默认输入可直接交给三维 WarpX，计算期间不依赖其他项目或 Python 回调。

![静态磁通与密度](fig/equilibrium.png)

## 1　物理参数

| 量 | 本模型的初始值 | 选择依据 |
|---|---:|---|
| 分离面半径、全长 | 0.400 m、0.800 m | 保留原参考半径，取球形分离面 |
| 拉长比 $E=l_s/(2r_s)$ | 1.000 | 研究短而宽的 FRC |
| 闭合磁面内离子密度峰值 | $2.00\times10^{21}\ \mathrm{m^{-3}}$ | 原范围 $10^{21}$ 至 $10^{22}$ 内的首个试值，峰值位于磁零环 |
| 解析分离面内体积平均密度 | $1.023\times10^{21}\ \mathrm{m^{-3}}$ | 由剖面积分得到 |
| 背景离子密度 | $2.00\times10^{20}\ \mathrm{m^{-3}}$ | 取峰值的 10%，避免零密度奇点，外部有等离子体 |
| 温度 | $T_i=750$ eV，$T_e=150$ eV | 离子与电子温度之比初始为 5∶1，离子可随演化升降温 |
| 工质与初始流动 | 完全电离纯氢，离子平均流速为零 | 等温、无质量电子流体承担平衡电流，质子具有热运动 |
| 轴心和远处的轴向场 | −0.7224 T、+0.4816 T | 由压力平衡和外场匹配计算，环向磁场为零 |
| 解析初始捕获极向磁通 | 90.78 mWb | 按完整圆盘的磁通计，超过原参考下限 20 mWb |
| 计算域 | 三轴各 −0.80 至 +0.80 m | 周期边界，外部有固定的补偿电流，未建模实验真空室或壁面 |

密度峰值出现在 $r=a/\sqrt{2}=0.2828$ m、$z=0$ 的整圈上。这里的磁零环是磁场为零的圆环。轴上密度仅为背景值，因而通过轴线的截面会看到上下两个密度峰。这是同一环状分布的两个切面。

## 2　平衡怎样建立

以 $r=\sqrt{x^2+y^2}$、$R=\sqrt{r^2+z^2}$、$a=0.4$ m 表示柱半径、球半径和分离面半径。取 $B_c>0$，令 $\psi=r A_\phi$，完整圆盘磁通为 $2\pi\psi$。内区采用 [Hill 涡模型的磁通函数，见式 (4)–(5)](https://w3.pppl.gov/ppst/docs/glasser2022rsi.pdf#page=3)，选用轴心场为负的极性。

$$
\psi=\begin{cases}
\frac{B_c}{2}r^2(R^2/a^2-1), & R\le a,\\
\frac{B_c}{3}r^2[1-w(R)a^3/R^3], & R>a .
\end{cases}
$$

在 $R\le0.52$ m 处 $w=1$。因此分离面外侧先接到无电流的匀场加偶极场，磁场在分离面连续。$0.52<R<0.76$ m 内令 $u=(R-0.52)/0.24$，$w=1-10u^3+15u^4-6u^5$，再向外 $w=0$。这样盒子边缘得到均匀轴向场，避免周期拼接时横向磁场跳变。外层电流仅用于维持这一边界模型。远处场和背景等离子体会影响稳定性，需要单独检验其敏感性。

闭合区内取

$$
n=n_b+4(n_p-n_b)\frac{r^2}{a^2}\left(1-\frac{R^2}{a^2}\right),\qquad
p=e(T_i+T_e)n,\qquad
B_c^2=\frac{8}{5}\mu_0 e(T_i+T_e)(n_p-n_b).
$$

温度按 eV 数值代入，$e$ 为正元电荷，外区 $n=n_b$。由 $B_r=-\partial_z\psi/r$、$B_z=\partial_r\psi/r$ 得到内区电流 $J_\phi=-5B_c r/(\mu_0a^2)$，正好满足 $\mathbf{J}\times\mathbf{B}=\nabla p$。磁通从分离面到磁零环的差值为 $\pi B_c a^2/4$。在此模型中，半径、温度、密度及背景给定后，磁通已经确定。

按照 [WarpX 混合模型的欧姆定律](https://warpx.readthedocs.io/en/26.10/theory/models_algorithms/kinetic_fluid_hybrid_model.html)，取电子多方指数 1、零电阻和零离子平均流速，平衡电场为 $\mathbf E=T_i\nabla\ln n$，电势为 $-T_i\ln(n/n_b)$ V。各向同性、等温、无漂移的质子麦克斯韦分布可写成单粒子总能量的函数，因而在连续静态场中满足无碰撞动力学方程。数值采样只有有限个粒子，平衡会出现误差。

### 离散场与外围电流

- 在 Yee 交错网格上，由 $\mathbf A=(-y,x,0)\psi/r^2$ 的离散旋度初始化总磁场，由电势的负梯度初始化电场。轴上直接用解析极限。电场、磁场只在初始时刻赋值。
- 默认方式先在网格面上算 $\mathbf H=\chi(\mathbf B-\nabla_h V)/\mu_0$，其中 $V=B_c z(2+a^3/R^3)/3$ 是未截断外部磁场的标量势，$\chi$ 在 $R>0.46$ m 取 1，其余取 0。然后令 $\mathbf J_{\rm ext}=\nabla_h\times\mathbf H$。因此分离面内部没有外加电流，外部补偿电流在离散网格上也无散度。
- 程序通过 [WarpX 外部电流参数](https://warpx.readthedocs.io/en/26.10/usage/parameters.html#maxwell-solver-kinetic-fluid-hybrid) 扣除外围线圈贡献。早期对照方式先求旋度再在 0.46 m 截断电流，会在该处引入小的散度，保留用于对照。两种方法均未用固定电流强行维持核心。
- 这套外场匹配专用于 $E=1$。研究 $E\ne1$ 时还需重新求解外部匹配、压力和电流。不能只把 $z$ 坐标拉长。

## 3　在本机复现

在本文件所在目录打开 PowerShell。已用本机 warpx-env 环境的三维双精度 WarpX 验证。选一个不存在的输出目录以保护旧数据。初次生成约 708 万个宏粒子，13 帧三维场约 245 MB。运行程序会将日志写入算例目录。

```powershell
$py = 'F:/miniconda3/envs/warpx-env/python.exe'
& $py validate.py
& $py prepare.py runs/my_static
& $py run_local.py runs/my_static --threads 3
& $py diagnose.py runs/my_static
& $py trace.py runs/my_static
```

默认每轴 64 格，每格 $3^3=27$ 个质子宏粒子，主步 1 ns，每步 4 个磁场子步，每 10 ns 保存一次场，共 120 ns。默认随机种子为 17。多线程分配可能改变初始速度样本，即使指定同一种子也不保证逐粒子相同。脚本按回旋时间、热速度和 Hall 项估算步长上限，不替代时间步收敛检验。

换温度或密度时，程序会按 5∶1 重算电子温度，再重算磁场、极向磁通和质子热速度。例如仅改变温度至 600 eV，可运行下列命令。

```powershell
& $py prepare.py runs/ti600 --ti 600 --peak 2e21 --fraction 0.10 --seed 31
```

如直接用可执行程序，请在新生成的算例目录内执行 `warpx.3d inputs`，将程序名替换为实际路径。可通过环境变量 `WARPX_EXE` 指定程序。本次未向超算提交作业。

## 4　文件结构

```text
simulation for scientific research/
├── README.md                   模型、参数、复现命令
├── RESULTS.md                  结果、误差与使用范围
├── hill.py                     解析平衡和特征尺度
├── prepare.py                   生成独立 WarpX 输入
├── run_local.py                 调用本机三维 WarpX
├── plotfile.py                  读取双精度三维场
├── diagnose.py                  力平衡、磁通、形状与温度
├── trace.py                     三维磁力线双向追踪
├── validate.py / validation.json  独立核算解析力平衡和网格散度
├── figures.py / fig/            现有算例的作图脚本与图片
└── runs/
    ├── reference64/             默认模型，120 ns
    ├── repeat64/                默认模型独立复跑，只存首尾场
    ├── base64/                  早期外围电流方式，64³
    ├── coarse48/                48³，每格 27 个粒子
    ├── noise48/                 48³，每格 8 个粒子
    └── hold48/                  48³，延长至 1.20 µs
```

各算例中，`inputs` 为可执行输入，`parameters.json` 和 `execution.json` 记录模型与程序信息，`warpx.log` 和 `warpx_used_inputs` 记录实际运行。三维场在 `fields/`，逐步统计在 `diags/reducedfiles/`，诊断在 `metrics.csv`、`checks.json`、`lines.csv` 和 `lines.json`。使用 `figures.py` 可复画本次保存的图。

