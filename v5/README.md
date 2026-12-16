# V5　移植到 HIP 多卡并细化静态 FRC 网格

[物理参数与对照方法](PARAMETERS.md) · [三组待运行的参数](parameters.csv) · [Linux V4 参照](../linux_v4/README.md) · [项目首页](../README.md)

先用 112³ 的同一初态检验移植，再评估 160³ 网格能否降低绕轴四次的磁场起伏。首次移植对照只计算 120 ns。当前三个算例均未取得 HIP 演化结果。

**2026 年 12 月 16 日进度**　[Linux V4 的 120 ns 对照已通过](../linux_v4/RESULTS.md)。V5 的程序已放入超算个人目录，三套输入准备和脚本语法检查通过。前期仅用单独的初始化文件做 HIP 语法检查。完整工程已在 16:08 解包，尚未完整编译、链接或提交 V5 作业。

## 沿用的计算配置

沿用形成与传输算例使用的 WarpX 26.11、AMReX 26.11、HIP 和 MPI。单节点 8 张 DCU，每张卡分配 1 个 MPI 进程，每进程申请 16 核。场和粒子使用双精度，`WarpX_PYTHON=OFF`。构建脚本沿用旧程序的架构设置、SHCA Open MPI 和 msgpack 库路径，单独构建。静态平衡使用自身的物理参数和周期边界。

离线预处理仍使用科学计算 Python 来产生 V4 的离散平衡及粒子数组。每个进程负责一份初态数据。WarpX 在初次场求解之前读入原生交错网格上的磁场、电场和补偿电流。MPI 在八个进程间交换三组场数组以构造重复节点和周期边界的保护层。粒子由 WarpX 的 `AddNParticles` 接口读入并按位置分配。每个格内位置保存一个权重与四组三维速度，加载时再补上四组反向速度。

## 文件结构

```text
v5/
├── README.md、PARAMETERS.md、parameters.csv
├── env.sh、build.sh              站点环境和独立构建
├── integrate.py、LowEFRC.H       在 WarpX 26.11 中加入初始化代码
├── initial.py                   生成八份交错场和粒子数据
├── prepare.py                   输入文件、空间估计和作业结束检查
├── submit.sbatch、rank.sh        作业提交与每个进程的设备分配
├── verify.py                    112³ 的跨平台七帧对照
├── grid_report.py               160³ 与 V4 同时刻的比较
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

通过移植对照后，`sbatch --parsable v5/submit.sbatch 160 120` 才用于网格试验。更长的 1600 步需要单独决定，根据实际短跑速度重设 `--time` 与 `--time-min`。两次计算都从同一个平衡开始。默认不会自动续交。加密结果在 `results/grid_comparison.csv`，不按 112³ 的严格复现容差来判定网格改进。

## 验证范围

本机已用小网格检验八份数据的读回顺序，逐值复核位置、速度、权重和场。完整 112³ 初态生成了 89,915,392 个宏粒子，加载统计与 V4 相同。160³ 已检查静态密度和交错场。用 V4 资料分成八块验证过读取、判定和逐帧比较。在超算上单独检查过初始化代码的编译器日志，旧工具链有返回值等警告。真实 HIP 运行的初始化、分块通信、磁场推进速度及数值差异仍需测量。
