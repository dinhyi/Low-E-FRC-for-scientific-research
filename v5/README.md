# V5　移植到 HIP 多卡并细化静态 FRC 网格

[物理参数与对照方法](PARAMETERS.md) · [作业参数表](parameters.csv) · [八卡复现结果](HIP_CHECK.md) · [Linux V4 参照](../linux_v4/README.md) · [项目首页](../README.md)

**[160³ 已完成 1.60 µs 的无外加扰动试验](RESULTS.md)**，实际用时 6 分 49 秒。相比 V4 的 112³，末帧磁场 n=4 扰动从 1.567% 降到 0.671%。未平滑磁场的变化仍约为 12%。112³ 的八卡程序也已复现 Windows 和 Linux V4 前 120 ns 的结果。

**使用限制**　从 1.252 µs 起，全域最大电场连续超过 0.5 MV/m。[三维场定位](fig/field_peaks.png)显示末帧的强电场集中在外围过渡区。建议暂用 0–1.20 µs 复核大尺度趋势，整段仍保留 V4 对照。

**2026 年 12 月 16 日**　[Linux V4 的 120 ns 对照已通过](../linux_v4/RESULTS.md)。V5 的独立编译与链接已完成。编译时比较了已有 26.11 目标文件的编译选项、源文件和头文件依赖，复用 337 个未改变的目标文件。初始化和求解器代码分别从 V5 的独立源码重新编译。旧版可执行程序保留在原处。

## 沿用的计算配置

沿用形成与传输算例使用的 WarpX 26.11、AMReX 26.11、HIP 和 MPI。单节点 8 张 DCU，每张卡分配 1 个 MPI 进程，每进程申请 16 核。场和粒子使用双精度，`WarpX_PYTHON=OFF`。构建脚本沿用旧程序的架构设置、SHCA Open MPI 和 msgpack 库路径，单独构建。静态平衡使用自身的物理参数和周期边界。

离线预处理仍使用科学计算 Python 来产生 V4 的离散平衡及粒子数组。每个进程负责一份初态数据。WarpX 在初次场求解之前读入原生交错网格上的磁场、电场和补偿电流。MPI 在八个进程间交换三组场数组以构造重复节点和周期边界的保护层。粒子由 WarpX 的 `AddNParticles` 接口读入并按位置分配。每个格内位置保存一个权重与四组三维速度，加载时再补上四组反向速度。

## 文件结构

```text
v5/
├── README.md、PARAMETERS.md、parameters.csv
├── HIP_CHECK.md                 112³ 在三种计算环境中的复现结果
├── RESULTS.md                   160³ 与 112³ 的对比、适用范围和计算成本
├── env.sh、build.sh              站点环境和独立构建
├── integrate.py、LowEFRC.H       在 WarpX 26.11 中加入初始化代码
├── initial.py                   生成八份交错场和粒子数据
├── prepare.py                   输入文件、空间估计和作业结束检查
├── submit.sbatch、rank.sh        作业提交与每个进程的设备分配
├── verify.py                    112³ 的跨平台七帧对照
├── grid_report.py               160³ 与 V4 同时刻的比较
├── plot_grid.py、fig/            本机绘图程序与网格对照图
├── field_peaks.py、plot_peaks.py  定位三维场峰值、统计固定球内粒子与温度、绘制峰值图
├── results/                     各作业输入、计时、逐步诊断和对照表
├── reference112.csv             V4 的 15 个采样时刻
├── package.py                   打包源程序与小型参照数据
└── runs/                        临时文件、测试和原始数据，排除在 Git 外
```

在本机工程根目录运行 `python v5/package.py` 生成超算用程序包，不包含旧的模拟数据。`python v5/prepare.py --cells 160 --steps 120` 只显示参数及存储预算。

## 超算执行顺序

仅在 Linux V4 结果经过审阅后使用下列步骤。目标目录为个人目录 `$HOME/low_e_frc/v5`，其中 `v1/` 到 `v5/` 是项目源程序，`source/` 和 `build/` 为独立的 WarpX 源码与构建目录。环境依赖原有 `$HOME/software/warpx-26.11.tar.gz`、`$HOME/software/amrex-26.11` 和 Linux V4 环境。旧的形成模拟可执行文件缺少当前的粒子和场加载程序，请保留原文件，单独编译本版。

```bash
cd "$HOME/low_e_frc/v5"
if [[ ! -d v5 ]]; then tar xzf hill_hip.tgz; fi
bash v5/build.sh > build.log 2>&1
```

编译成功后，`sbatch --parsable v5/submit.sbatch` 仅提交 112³ 的 120 ns 移植对照。`runs/job-作业号/results/summary.json` 给出对照结果。程序读取超算同一用户下的 Linux V4 完整场，以及随程序提供的 Windows V4 参照值。

通过移植对照后，在超算上分两次提交加密试验。下面的命令沿用本轮的墙钟设置。两次作业之间先检查短算例的结果和剩余空间。脚本不会自动续交。

```bash
sbatch --parsable --time=00:15:00 --time-min=00:15:00 v5/submit.sbatch 160 120

# 将 1438721 换成对应的已完成短算例号，保留它的 initial/ 目录。
FRC_INITIAL_JOB=1438721 sbatch --parsable --time=00:20:00 --time-min=00:20:00 v5/submit.sbatch 160 1600
```

加密作业的 `runs/job-作业号/results/grid_comparison.csv` 比较两套网格的物理量。两套网格的离散初态略有差别，移植复现的数值容差只适用于同一网格。

160³ 长算例可通过环境变量 `FRC_INITIAL_JOB` 指定已完成的 160³ 短算例作业号。程序会核对原作业状态、物理参数、速度种子和八个数据块的大小，直接读取原作业的初态，从第 0 步重新积分。这样能避免再次生成 3.70 GB 初态，长算例需新增约 5.34 GB 的空间预算。运行期间必须保留短算例的 `initial/` 目录。默认不设该变量时，仍独立生成一份新初态。

## 验证范围

本机已用小网格检验八份数据的读回顺序，逐值复核位置、速度、权重和场。在超算上，112³ 初态加载了 89,915,392 个宏粒子，160³ 加载了 262,144,000 个。程序逐次检查设备分配、实际磁场子步、宏粒子数和权重、诊断时间轴以及每帧的八个分块。编译器曾报告旧工具链中的返回值警告，作业中的 WarpX 运行警告另查各组 `timing.json` 和原始日志。

在本机工程根目录可从对照表重新绘图。短算例把下方的 `1600` 换成 `120`。

```bash
python v5/plot_grid.py --csv v5/results/hill160_1600/grid_comparison.csv --out v5/fig/hill160_1600.png
python v5/plot_grid.py --csv v5/results/hill160_1600/grid_comparison.csv --out v5/fig/background_1600.png --background
python v5/plot_peaks.py
```

从工程根目录运行 `python v5/field_peaks.py runs/job-1438778 0 800 1200 1400 1600` 可以从超算三维场重新输出峰值表，时间单位为 ns。首次诊断通过标准输入执行了这份脚本，后续生成的程序包也包含该文件。V4 在本机使用 `python v5/field_peaks.py v4/runs/hill112 0 800 1200 1600`。从 V4 本机 `diags/reducedfiles/extrema.txt` 取步号和电场、磁场最大值三列作为 `v4_maxima.csv`，同一目录的 `energy.txt` 对应 `v4_energy.txt`。
