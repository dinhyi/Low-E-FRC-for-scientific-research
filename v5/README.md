# V5　静态 FRC 的 Hill 160³ 标准基准

[参数说明](PARAMETERS.md) · [作业参数表](parameters.csv) · [计算结果](RESULTS.md) · [四次作业记录](results/jobs.csv) · [八卡复现](HIP_CHECK.md) · [项目首页](../README.md)

**默认长算例复现作业 [1438969](results/hill160_1600_dt05/)**。160³ 网格，格距 10 mm，每格 64 个宏粒子。主步长 0.5 ns，每步 8 个磁场子步，每个子步 0.0625 ns。共 3200 步，模拟时长 1.60 µs。使用 1438721 的初态时，八卡实测用时 12 分 56 秒。没有加入电阻率、超电阻率、滤波或外加稳定场。

**选择理由**　同一初态下，[1 ns 对照 1438778](results/hill160_1600/) 的外围短波增强，最大电场自 1.252 µs 起超过 0.5 MV/m。步长减半后，全程最大电场降至 0.1451 MV/m，末帧磁场 n=4 仍为 0.6752%。这项调整主要减弱了外围异常。主步和磁场子步同时变短，尚未做 1 ns / 16 子步的独立对照，也未测试方案 B 的超电阻率或滤波。详见[步长对照与机理检查](time_step_A/README.md)。

**数据范围**　标准组每步记录电磁场极值和粒子数，每 10 ns 记录密度极值，每 20 ns 记录质子动能。三维场只有 **0、1.40、1.60 µs** 三帧，无法由此拟合连续的模增长率。保留 1 ns 组的 15 帧用于排查，引用时请标出作业号。

**2026 年 12 月 16 日**　[Linux V4 的 120 ns 对照已通过](../linux_v4/RESULTS.md)。V5 的独立编译与链接已完成。编译时比较了已有 26.11 目标文件的编译选项、源文件和头文件依赖，复用 337 个未改变的目标文件。初始化和求解器代码分别从 V5 的独立源码重新编译。旧版可执行程序保留在原处。

## 沿用的计算配置

沿用形成与传输算例使用的 WarpX 26.11、AMReX 26.11、HIP 和 MPI。单节点 8 张 DCU，每张卡分配 1 个 MPI 进程，每进程申请 16 核。场和粒子使用双精度，`WarpX_PYTHON=OFF`。构建脚本沿用旧程序的架构设置、SHCA Open MPI 和 msgpack 库路径，单独构建。静态平衡使用自身的物理参数和周期边界。

离线预处理仍使用科学计算 Python 来产生 V4 的离散平衡及粒子数组。每个进程负责一份初态数据。WarpX 在初次场求解之前读入原生交错网格上的磁场、电场和补偿电流。MPI 在八个进程间交换三组场数组以构造重复节点和周期边界的保护层。粒子由 WarpX 的 `AddNParticles` 接口读入并按位置分配。每个格内位置保存一个权重与四组三维速度，加载时再补上四组反向速度。

## 文件结构

```text
v5/
├── README.md、PARAMETERS.md、parameters.csv
├── HIP_CHECK.md                 112³ 在三种计算环境中的复现结果
├── RESULTS.md                   标准组、时间步长对照和历史网格对照
├── env.sh、build.sh              站点环境和独立构建
├── integrate.py、LowEFRC.H       在 WarpX 26.11 中加入初始化代码
├── initial.py                   生成八份交错场和粒子数据
├── prepare.py                   输入文件、空间估计和作业结束检查
├── submit.sbatch、rank.sh        作业提交与每个进程的设备分配
├── verify.py                    112³ 的跨平台七帧对照
├── grid_report.py               160³ 与 V4 同时刻的比较
├── plot_grid.py、fig/            本机绘图程序与网格对照图
├── field_peaks.py、plot_peaks.py  定位三维场峰值、统计固定球内粒子与温度、绘制峰值图
├── results/
│   ├── jobs.csv                 4 次作业的时间、资源和三维场占用
│   ├── hill160_1600_dt05/       1438969，0.5 ns 标准组
│   ├── hill160_1600/            1438778，1 ns 历史对照
│   ├── hill160_120/             1438721，160³ 短算例和长算例初态来源
│   └── hill112_120/             1438683，112³ 移植复现
├── time_step_A/                 步长试验脚本、原始诊断、空间谱和对照图
├── storage_20261216/            当日超算存储整理记录
├── reference112.csv             V4 的 15 个采样时刻
├── package.py                   打包源程序与小型参照数据
└── runs/                        临时文件、测试和原始数据，排除在 Git 外
```

## 本地预览

在项目根目录运行以下命令。省略 `--out` 只打印配置与空间预算，既不生成初态也不提交作业。

```bash
python v5/prepare.py
python v5/prepare.py --cells 160 --duration-ns 1600 --dt-ns 1
python v5/prepare.py --cells 160 --duration-ns 120
python v5/prepare.py --cells 112 --duration-ns 120
```

第一条默认生成标准组的参数，第二条用于 1 ns 对照。`--duration-ns` 指物理时长，`--steps` 指主步数，二者互斥。为兼容旧脚本，显式传 `--steps 1600` 仍对应 1 ns 对照，`--steps 3200` 对应 0.5 ns 标准组。两个短算例均使用 1 ns。

## 在超算复现

本机运行 `python v5/package.py` 生成 `v5/runs/hill_hip.tgz`，只含运行源码、说明和小型参照数据。将程序包放在个人目录 `$HOME/low_e_frc/v5`，该目录下另有 `v5/` 源码子目录。每次更新都需解包以使用新版脚本。包内没有 `runs/`、`source/` 和 `build/`。

```bash
cd "$HOME/low_e_frc/v5"
tar xzf hill_hip.tgz
# 首次部署或更换初始化代码时才需要编译
bash v5/build.sh > build.log 2>&1
```

编译依赖 `$HOME/software/warpx-26.11.tar.gz`、`$HOME/software/amrex-26.11` 和 [Linux V4 环境](../linux_v4/README.md)。现有 V5 可执行文件支持这两种步长，本次只更新输入及分析脚本，无需重编译。旧形成模拟的可执行文件没有静态初态加载程序。

提交脚本按顺序接收每轴网格数、**模拟时长（ns）** 和主步长（ns）。不带参数会运行 160³ 标准组，墙钟默认 25 分钟。下列命令各自独立，按需选用。提交前查看实际剩余配额。程序同时读取文件系统可用量和可选的 `FRC_QUOTA_FREE_BYTES`，以较小值检查。

```bash
# 标准组，复用已核验的 160³ 初态，与作业 1438969 一致
FRC_INITIAL_JOB=1438721 sbatch --parsable v5/submit.sbatch

# 无可复用初态时独立生成，显式写出标准参数
FRC_INITIAL_JOB= sbatch --parsable v5/submit.sbatch 160 1600 0.5

# 历史长算例，1 ns 主步长，保存 15 帧
FRC_INITIAL_JOB=1438721 sbatch --parsable --time=00:20:00 --time-min=00:20:00 v5/submit.sbatch 160 1600 1

# 两个短算例，独立初态
FRC_INITIAL_JOB= sbatch --parsable --time=00:30:00 --time-min=00:30:00 v5/submit.sbatch 112 120
FRC_INITIAL_JOB= sbatch --parsable --time=00:15:00 --time-min=00:15:00 v5/submit.sbatch 160 120
```

`FRC_INITIAL_JOB` 指向已完成的 160³、120 ns 短算例。程序核对作业状态、物理参数、速度种子和八块初态数据，从第 0 步积分。请在运行期间保留源作业的 `initial/`。标准组复用初态需预留 1.27 GB，独立生成需 5.53 GB。历史 1 ns 组相应约需 5.34 GB 和 9.60 GB。[存储整理记录](storage_20261216/README.md)给出当时的实测占用。

## 验证与取数

作业目录为 `runs/job-作业号/`。脚本核对 8 个不同设备、磁场子步、粒子数和权重、诊断时间轴及各帧的 8 个场分块。112³ 的复现结果见 `results/summary.json`。160³ 的 `results/grid_comparison.csv` 与 `results/grid_summary.json` 按物理时间匹配 Windows V4 参照。同网格复现的误差容限不能直接用于两套网格。

本机从[标准结果表](results/hill160_1600_dt05/grid_comparison.csv)绘图时只标出三个实测点。[磁场与磁通](fig/hill160_1600_dt05.png)使用默认选项，加 `--background` 可看[低阶分量及未平滑场变化](fig/background_1600_dt05.png)。`plot_peaks.py` 仍用于 1 ns 历史对照。

```bash
python v5/plot_grid.py --csv v5/results/hill160_1600_dt05/grid_comparison.csv --out v5/runs/hill160_1600_dt05.png
```

在有三维场的超算工程根目录，`field_peaks.py` 接收**步号**，输出表首列为纳秒。使用同一科学计算 Python 环境运行。

```bash
"$HOME/low_e_frc/linux_v4/env/bin/python" v5/field_peaks.py runs/job-1438969 0 2800 3200
"$HOME/low_e_frc/linux_v4/env/bin/python" v5/field_peaks.py runs/job-1438778 0 800 1200 1400 1600
```

专项试验的[原始小型记录](time_step_A/run_1438969/)与[脚本说明](time_step_A/README.md)保留供复核。日常使用以 `results/hill160_1600_dt05/` 和 `prepare.py` 为准。原始三维场不随 Git 分发。
