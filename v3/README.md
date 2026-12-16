# 第三轮　静态 FRC 实验平台

[共用物理参数](../README.md#共用物理参数) · [V3 参数与改动](PARAMETERS.md) · [两组 96³ 参数表](parameters.csv)

[研究报告](REPORT.md)　·　[平衡方程与边界](MODEL.md)　·　[场数据核验](analysis/verification.json)　·　[上一轮](../v2/REPORT.md)

本轮将连续平衡求解、三维加载、时间推进、结果复核分开。代码在工程根目录的同一个 Git 仓库里，沿用第一、二版的通用函数。运行版本可以通过 `git show 0af14b1:v3/evolve.py` 等命令查看。三维场和较大日志都保留在本机，Git 只保存程序、表格、图、报告及校验清单。

```text
simulation for scientific research/
├── README.md                         总入口
├── v1/
│   ├── hill.py、prepare.py、experiment.py  解析参照和 WarpX 公共设置
│   ├── balance_scan.py、lattice.py         原有交错网格算子和场写入
│   ├── plotfile.py、diagnose.py、trace.py  三维场读取、形状和磁力线
│   └── study/                            第一轮正式算例及分析
├── v2/                               v2.0.0，含原 120 ns 参照
└── v3/
    ├── README.md、MODEL.md、REPORT.md  运行、模型和结果
    ├── solver.py、equilibrium.py       自洽平衡与真空延拓
    ├── independent.py                 独立差分、物理积分和求解精度复核
    ├── mesh.py                        将连续解变成可加载的场和权重
    ├── edge.py、refine.py              实际网格与局部细网格检查
    ├── reference.py、evolve.py         两个独立的 1.6 µs 入口
    ├── status.py、replay.py            进度及旧版 7 帧复现检查
    ├── reduce_run.py、compare.py       逐帧复核和配对比较
    ├── azimuth.py                     三维磁场变化的方位分解及精度检查
    ├── plots.py、archive.py            画图及原始数据核验
    ├── runs/
    │   ├── hill96_1600/               第二版初态重跑至 1.6 µs
    │   └── smooth96_1600/             平滑平衡三维计算
    ├── analysis/
    │   ├── independent.json           独立平衡检查
    │   ├── profiles.csv、screen.json    调形与外部补偿场
    │   ├── grid.csv、midplane.csv       离散误差和连续赤道剖面
    │   ├── refine*.csv                未校正权重时的细网格检查
    │   ├── replay.json                Hill 重跑和旧版的最大逐点差
    │   ├── history.csv、milestones.csv  时间曲线及关键时刻
    │   ├── field_lines.csv、slices.npz  双向追踪和纵截面
    │   ├── azimuth.csv、circle.csv      各方位分量占比和中平面圆周磁场
    │   └── verification.json、archive.json  统计和校验清单
    ├── fig/
    │   ├── equilibrium.png、mesh.png    压力、磁通和分离面网格
    │   ├── evolution.png、slices.png    时间演化与三维场纵截面
    │   ├── shape.png                  倾角、椭圆度与磁力线返回偏移
    │   └── azimuth.png                四次起伏的幅度和随时间的变化
    ├── logs/                          启动和汇总日志
    └── tmp/                           中途检查，不作为最终数据
```

## 本机复核

在 `simulation for scientific research` 根目录打开 PowerShell。本轮使用已验证的 Windows 三维双精度 CPU 版 PyWarpX，主时间步 1 ns，磁场子步 4 个，每 20 ns 输出 9 个网格量。Python 回调负责加载粒子、交错场和外部电流。单独执行 inputs 不会重现模拟。

两次运行都使用 10 个 OpenMP 线程，未使用 MPI 或 GPU。程序横幅中 WarpX 版本显示为 Unknown，下面的版本号与构建号取自两次运行所用环境的 conda 软件包记录。Python 的 pywarpx 包元数据也给出 26.10。

| 软件包 | 版本 | Windows 构建号 |
|---|---|---|
| warpx | 26.10 | `np2py311h4d75259_0` |
| amrex | 26.10 | `nompi_dp_hd9c6cb1_100` |
| pyamrex | 26.10 | `nompi_dp_py311hab1c4f4_100` |
| python | 3.11.10 | `hce54a09_3_cpython` |
| numpy | 2.4.6 | `py311h65cb7f3_0` |
| scipy | 1.17.1 | `py311h9c22a71_1` |
| matplotlib-base | 3.10.6 | `py311h43afe63_0` |

```powershell
$py = 'F:/miniconda3/envs/warpx-env/python.exe'
$env:PATH = 'F:/miniconda3/envs/warpx-env/Library/bin;F:/miniconda3/envs/warpx-env;' + $env:PATH
$env:PYTHONUTF8 = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '10'
$env:OMP_WAIT_POLICY = 'PASSIVE'
& $py v3/status.py
git log --oneline --decorate -8
```

可以按需要运行以下独立检查。状态查询仅读取最后写入的步数，实际完成以 `complete.json`、退出码和逐帧检查为准。以下计算均不启动 WarpX。

```powershell
# 连续平衡、交错网格和分辨率
& $py v3/independent.py
& $py v3/mesh.py
& $py v3/edge.py
& $py v3/refine.py
& $py v3/plots.py --initial

# 已经有三维场时执行
& $py v3/replay.py
& $py v3/compare.py
& $py v3/azimuth.py
& $py v3/plots.py
& $py v3/archive.py
```

正式结果使用两组全部帧。运行过程中可以在两组都已写完对应时刻后执行 `& $py v3/compare.py --through 120`，中途数据只写入 `v3/tmp/preview_120/`。检查脚本更新分析结果，保留原始三维场。原始目录的首次登记使用 archive.py 的 `--create` 参数，已有登记时拒绝覆盖。缺省核验会逐文件读取并按相对路径合并 SHA-256。它还会检查实际运行的源文件与 Git 提交是否吻合。

## 重新计算和版本约定

- 本版已经保留了正式输出。旧数据仍按 `0af14b1` 中的原路径核验。改用 `v1/` 路径后，新算例首次登记时会核对并保存当时的 Git 提交号，以后按该提交号复核。启动器遇到同名目录会拒绝覆盖。需要复算时用独立的工作目录及空的 `v3/runs/`。保留完整 Git 历史及原 `v2/runs/grid96_p64_s17_matched/` 的 inputs、parameters.json 和 loading.json。要做逐帧复现检查还需要原 fields 目录。
- 启动基准的命令为 `& $py v3/reference.py`。第二版没有粒子重启数据，所以重新从第 0 步出发。基准核对第二版源码散列及实际输入，只改总步数。目录调整涉及的脚本由 [路径变更校验程序](../v2/source_paths.py) 逐一核对调整前后的 SHA-256，原始记录保留不变。输入中的旧版注释为保持字节一致而保留。
- 平滑组使用 `& $py v3/evolve.py`。它读基准输入和参数以保持设置一致。两组各写自己的目录，不相互读取运行时的粒子或场。平滑组使用的压力函数、磁场和真空调形参数见 `parameters.json` 中的 model。正反配对与速度校正沿用 v2/velocity.py。
- 进行独立试验时应给新版本分配独立目录、参数和对照名。仅在改变单个受控因素时才能单独归因。本轮两个模型的压力函数、真空调形场、磁通及斜向轮廓均有差异。版本标签记录程序和报告，无法从 Git 单独恢复未纳入版本库的原始场。
