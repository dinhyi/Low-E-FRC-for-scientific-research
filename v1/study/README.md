# 静态 FRC 研究版运行说明

[共用物理参数](../../README.md#共用物理参数) · [V1 参数与改动](../PARAMETERS.md) · [逐组参数表](../parameters.csv)

先读 [研究结果](REPORT.md)。本目录保存研究版结果，上一级目录保留原有输入和报告。所有命令在本文件的上一级目录 `simulation for scientific research/v1` 执行。

## 目录与入口

```text
simulation for scientific research/v1/
├── README.md、RESULTS.md、runs/          原始 Hill 解和首次验证
├── hill.py、prepare.py、plotfile.py        解析平衡、参数和读场
├── diagnose.py、trace.py                  密度矩、磁通、磁力线
├── balance_scan.py                        初始力平衡扫描及粒子权重修正
├── lattice.py、experiment.py              写入交错场与粒子，运行单组试验
├── series.py                              正式算例及全部参数
├── study_analysis.py、harmonics.py        数值对照、复振幅、三维方位角分解
├── study_plots.py、mode_maps.py           结果图和柱密度图
├── study_verify.py                       逐帧检查保存的场、参数和时间
└── study/
    ├── README.md、REPORT.md                复算说明和结论
    ├── balance/                           初始平衡误差、独立检查和推导
    ├── runs/                              各组正式三维场和日志
    ├── analysis/                          比较表、曲线和投影数据
    ├── fig/                               报告图片
    ├── validation_logs/                   CPU 交叉检查和已排除的 GPU 测试
    ├── tmp/                               检查排版用的缩小预览图
    └── logs/                              批量执行日志
```

## 复算

本机 Windows 使用 `warpx-env` 的三维双精度 CPU 版 PyWarpX。工作站中的 CUDA 版在初始场读取和磁场演化的测试中失效，正式数据全部来自 CPU。未修改软件环境，未调用超算。

**只运行研究版目录下的 inputs 将得到空的粒子初态。** 加载程序在 WarpX 的 beforeInitEsolve 回调中写入三个磁场分量、三个电场分量、外围电流及纯氢宏粒子。输入文件里的极小外部电流常数用于分配网格数组，在第 0 步以前全量覆盖。程序在读回第 0 步时检查密度和场，拒绝丢失或冻结的磁场。

```powershell
$py = 'F:/miniconda3/envs/warpx-env/python.exe'
$env:OMP_NUM_THREADS = '6'
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_WAIT_POLICY = 'PASSIVE'
$env:PYTHONUTF8 = '1'
$env:PATH = 'F:/miniconda3/envs/warpx-env/Library/bin;F:/miniconda3/envs/warpx-env;' + $env:PATH

# 列出算例、物理设置和完成状态，不启动计算
& $py series.py

# 下列示例生成新目录，已存在时拒绝覆盖。初次复算只需第一条。
& $py experiment.py my_control --balance poisson --cells 48 --duration_ns 120 --sample_ns 20
& $py experiment.py my_tilt --balance poisson --cells 48 --mode 1 --amplitude 1.5 --duration_ns 600
& $py experiment.py my_ellipse --balance poisson --cells 48 --mode 2 --amplitude 0.04 --duration_ns 600
```

单组默认网格 48³，每格 8 个位置，每个位置一对质子，主时间步 1 ns，磁场子步 4 个。上面的 `--balance poisson` 对初始压力和权重做离散修正。缺省 `--balance hill` 仅用于重现原剖面对照。成对比较要对相同网格、时间步、种子和输出设置运行零扰动及正负两个幅度。正式算例统一采用 [series.py](../series.py) 的参数。

| 算例名称 | 含义 |
|---|---|
| correct40、correct48、correct64、correct80 | 40³ 至 80³，均为 16 个宏粒子每格，120 ns |
| unadjusted48、random48 | 未修正密度与初始电场、改用独立随机速度，分别对照 correct48 |
| double48、quad48 | 每个位置两对和四对，每格合计 32 和 64 个粒子 |
| sub2、sub8 | 1 ns 主步，与 correct48 的 4 子步比较 |
| halfdt、quarterdt | 主步 0.5、0.25 ns，固定每步两个磁场子步 |
| free、tilt_p、tilt_m、ellipse_p、ellipse_m | 样本 A，种子 17，40³，1.60 µs。p 和 m 分别表示正、负扰动 |
| 后缀 _s53 | 样本 B，种子 53，与 A 同长度 |
| 后缀 _s31、_fine、_half | 依次为第三组抽样、48³、半强度，均到 0.60 µs。半幅与主试验共用无扰动对照 |

同一组正负扰动共享位置、热速度和几何参数，初始权重和欧姆电场按各自扰动计算。无扰动时校正算法保持总粒子权重。模式试验每 20 ns 保存一次三维场和降维诊断，初态检查组每步记录场极值及总粒子数。三维场位于各自 `fields/`，汇总曲线见 `metrics.csv`，磁力线偏差见 `lines.json`。若另建试验，请用新名称，脚本不会接着旧场自动续算。

## 只复核已保留的数据

```powershell
& $py balance_scan.py
& $py study_analysis.py
& $py harmonics.py
& $py study_plots.py
& $py mode_maps.py
& $py study_verify.py
```

最后一条命令按 [正式算例清单](analysis/manifest.csv) 逐帧读取九个场量，检查全部 36 组和 10 组配对响应，并生成 [数据核查摘要](analysis/verification.json)。覆盖同名分析表，不修改已保存的三维场。

这些命令不启动 WarpX。分析只纳入指定算例。图表的模式曲线按正负配对提取，未完成的组合不会混入。使用 [汇总表](analysis/baseline.csv)、[时间步对比](analysis/time_steps.csv)、[响应汇总](analysis/responses.csv)、[对照误差](analysis/comparison.csv)、[三维分解](analysis/harmonics.csv) 和 [加密积分核对](analysis/harmonics_finer_quadrature.csv) 可追溯报告中的数字。初态空间误差与原有的体心差分检查是不同口径，详见 [离散平衡推导](balance/README.md)。

