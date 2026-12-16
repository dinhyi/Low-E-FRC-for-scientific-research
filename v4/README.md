# 第四轮　低拉长比 FRC 的静态基准和四次方位扰动

[共用物理参数](../README.md#共用物理参数) · [V4 参数与改动](PARAMETERS.md) · [28 组新增计算的参数表](parameters.csv) · [V3 两组参照](../v3/parameters.csv)

**日常使用请先读 [实验平台使用说明](PLATFORM.md)。** 无扰动基准已保存。直接打开[四套基准的结果](analysis/baselines.csv)或查看[基准图](fig/hill112.png)，即可选用已有数据。下方的整批复核方式仅供复现本轮结果。

[研究报告](REPORT.md)　·　[算例目录](RUNS.md)　·　[试验设计](PLAN.md)　·　[起步误差](ORIGIN.md)　·　[第三轮报告](../v3/REPORT.md)　·　[第三轮方程与参数](../v3/MODEL.md)

本轮在原工程同一 Git 仓库的 `v4/` 内开发。本轮只读取 `v1/`、`v2/` 与 `v3/` 中的程序和数据。全部命令从 `simulation for scientific research` 运行。程序读取旧版本通用函数和已验证的两个基准组。

```text
simulation for scientific research/
├── README.md                     工程入口
├── v1/                           最初试跑、第一轮研究和共用脚本
├── v2/                           宏粒子数与动理学初态
├── v3/                           无扰动平衡的两组 96³ 基准
└── v4/
    ├── README.md、PLAN.md         目录、试验设计和复核步骤
    ├── PLATFORM.md                日常选型、计算成本与可复用的无扰动对照
    ├── baseline.py、baseline_plot.py 读取基准与绘制 Hill 112³ 的概览
    ├── REPORT.md                  结果、证据与解释范围
    ├── RUNS.md、register.py       实际运行过的算例、对应文件与版本
    ├── ORIGIN.md                  起步时的离散误差与验证
    ├── cases4.py、extensions.py   基本参数与独立方向对照
    ├── run.py、batch.py           计算准备、WarpX 加载与运行
    ├── loading.py                 位置、权重与速度分布
    ├── position_audit.py          逐格检查各顶点的电荷沉积与权重变化
    ├── loading_state.py           读取实际初始电磁场、离子温度和总动能
    ├── check_loading.py           额外对照的加载与短时推进检查
    ├── thread_check.py            不同线程数下的逐点复算
    ├── rotated.py                 同时旋转初始平衡与外场
    ├── wide.py                    保持格距不变，移远周期边界
    ├── fixed_particles.py         使用 96³ 的粒子样本推进 64³ 网格
    ├── induction.py、early.py     磁场推进的初始电场旋度及十组短时验证
    ├── refine_induction.py        初始变化率的细网格验证
    ├── source_terms.py            离散力平衡与密度差分项分解
    ├── response*.py               相反符号的小密度扰动与响应分析
    ├── probe_checks.py            核对两个方向的初始扰动形状和相位
    ├── preserve.py、data.py       输出核验及保留范围
    ├── measure.py、compare4.py    三维方位分解及对比
    ├── effects.py                 分开比较各因素，估计不同种子的重复性
    ├── status.py、audit4.py       运行状态、实际输入和文件检查
    ├── interpolation.py           独立重建方位分量，改变插值和采样角
    ├── evolution.py               分时段计算相对增速和空间分布变化
    ├── natural_modes.py           顺带记录无外加扰动时的倾角与密度二阶矩
    ├── moving_axis.py             让分解轴随等离子体质心和主轴移动
    ├── plots4.py、control_plots.py 分析图重绘
    ├── sections.py                保留各次起伏的横截面和整圈曲线
    ├── runs/<算例名>/             每组输入、运行版本、日志、三维场
    │   ├── fields/                0、400、800、1200、1600 ns 的完整原始输出
    │   ├── cubes/                 其他时刻的三维磁场与电荷密度
    │   └── complete.json          原始输出核验与 SHA-256 记录
    ├── analysis/
    │   ├── baselines.csv          四套基准的三维磁力线、磁通、形状和耗时
    │   ├── audit.json             原始数据校验记录及实际运行参数
    │   ├── replay.json            对照第三版两组已有的三维结果
    │   ├── induction.csv、.npz    初始磁场变化率和空间分量
    │   ├── first_steps.csv、.json 十组短时试验
    │   ├── comparison.csv         每组结果
    │   ├── pairs.csv              逐时刻配对对比
    │   ├── factor_effects.csv     各项对照与自身的参照条件比较
    │   ├── seed_statistics.csv    三个种子的幅度和复数分量差异
    │   ├── response*.csv          相反符号的微扰解与方位差
    │   ├── probe_checks.csv       主动施加的初始密度微扰与角向分解
    │   ├── natural_moments.csv    倾角和密度矩的自然变化
    │   ├── moving_axis.csv        固定轴与跟随密度主轴两种测量的差异
    │   ├── position_check.csv     位置变化与电荷、速度、权重的逐格复核
    │   ├── loading_state.csv      逐单元比较初态及计算期间离子动能变化
    │   ├── time_windows.csv       每一时间段的相对增速与空间分布
    │   ├── refine_induction.csv   不同格距的初始变化率
    │   ├── interpolation.csv      对真实场改变取样起点及插值阶数
    │   ├── synthetic_fields.csv   对已知解析场的方向复核
    │   ├── loading_checks/        额外短试验与线程数对照记录
    │   └── <算例名>/              history.csv、checks.csv、modes.npz
    ├── fig/                       分析图
    └── tmp/                       运行时临时数据
```

## 运行环境

采用 [第三轮同一环境](../v3/README.md)，Windows CPU 双精度、PyWarpX 26.10。主试验默认十个线程，实际线程数在每组 execution.json 中。对照检查还用到 psutil。

```powershell
$py = 'F:/miniconda3/envs/warpx-env/python.exe'
$env:PATH = 'F:/miniconda3/envs/warpx-env/Library/bin;F:/miniconda3/envs/warpx-env;' + $env:PATH
$env:PYTHONUTF8 = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '10'
$env:OMP_WAIT_POLICY = 'PASSIVE'
$env:OMP_DYNAMIC = 'FALSE'
```

## 日常查看和整批复现

以下两个命令读取保存的结果，不运行 WarpX。

~~~powershell
& $py v4/baseline.py hill80
& $py v4/baseline.py hill112
~~~

如需缩短后续批次，正在运行的算例可以先完整收尾。使用本版本 `batch.py` 启动的批次在每组完成归档和验证后，会检查 `v4/tmp/stop_after_算例名` 文件。例如，若希望在名为 `hill80` 的算例结束时停止同一队列，可在它完成前执行 `New-Item -ItemType File -Path v4/tmp/stop_after_hill80`。该操作只影响包含这个算例的队列。无需终止 WarpX 或改动输出目录。

<details>
<summary>完整复核步骤。含会重新运行短时模拟的命令，日常试验可以跳过。</summary>

```powershell
# 纯静态检查
& $py v4/rotated.py
& $py v4/induction.py
& $py v4/source_terms.py
& $py v4/refine_induction.py
& $py v4/wide.py
& $py v4/response.py
& $py v4/probe_checks.py
& $py v4/fixed_particles.py
& $py v4/position_audit.py

# 重新做 10 组 2 ns 的起步验证，会更新对应的分析文件
& $py v4/early.py
& $py v4/check_loading.py
& $py v4/check_loading.py smooth64_body_sin_plus smooth80_body_cos_minus
& $py v4/thread_check.py smooth96_1600 --threads 8

# 从已保留的三维场重新计算方位模，示例
& $py v4/preserve.py --verify smooth64
& $py v4/measure.py smooth96_1600 hill96_1600 smooth64
& $py v4/compare4.py
& $py v4/effects.py
& $py v4/response_analysis.py
& $py v4/interpolation.py
& $py v4/evolution.py
& $py v4/natural_modes.py
& $py v4/moving_axis.py
& $py v4/loading_state.py
& $py v4/sections.py --profile smooth --n 64
& $py v4/sections.py --profile smooth --n 80
& $py v4/sections.py --profile hill --n 64
& $py v4/baseline.py hill112 --refresh
& $py v4/baseline_plot.py
& $py v4/plots4.py --figures initial grid refine direction64 direction80
& $py v4/control_plots.py summary time seeds loading boundary_smooth response64
& $py v4/status.py
& $py v4/audit4.py --deep --strict
& $py v4/register.py
```

正式三维试验使用 `& $py v4/batch.py smooth64` 等命令。脚本拒绝覆盖原有算例。重算应在另一个完整工程目录中运行，保留旧的基准输入和 Git 历史，使用全新的 `v4/runs/`。前三版输入由原程序和回调加载。第四版同样需要回调来设置粒子、场和外加补偿电流，单独运行 inputs 无法复现。

若在独立副本里重算整批，可读取已经核验的第四版清单，按原来每个作业采用的线程数顺序重算。下面的命令会实际启动模拟。请只在准备重算的副本中执行，并将原工程的第三版数据按原目录结构放好。

```powershell
$runs = (Get-Content -Raw v4/analysis/audit.json | ConvertFrom-Json).runs.PSObject.Properties
foreach ($entry in $runs) {
    $env:OMP_NUM_THREADS = [string]$entry.Value.execution.threads
    & $py -u v4/batch.py $entry.Name
    if ($LASTEXITCODE -ne 0) { throw "WarpX 停在 $($entry.Name)" }
}
```

独立副本的新日志、耗时、运行版本和文件校验值会不同。用 `audit4.py --deep` 核对副本自己的原始数据，再对照两份工程的 `comparison.csv` 和每帧曲线。原工程的 `--strict` 还要求所有回执与 Git 中登记的原件相同。若需逐次复原代码版本，按 [RUNS.md](RUNS.md) 中的运行版本读取求解文件。

每个算例都按 20 ns 间隔输出全部 9 个网格量。程序核验全时序后，保留 5 个时刻的原始全域文件。另外 76 帧只保留中心立方体的 Bx、By、Bz、rho，按原有双精度和网格位置存储，不做插值。立方体半宽至少为 0.60 m 加一个插值余量，覆盖半径 0.40 m 球内的 5 cm 高斯平滑及其四倍标准差范围。每帧重新读取后与原始三维数据逐点比较。第三版两套基准仍保留完整的 81 帧。大文件保存在本机，Git 只保存代码、图表、方位分量、报告及校验记录。

</details>

## 如何读指标

- history.csv 的 B4_pct 为磁场相对于第 0 帧变化的第四个方位分量，以本组初始磁场的二范数为分母。B4_absolute_pct 为该时刻磁场本身的第四分量。B4_share_pct 表示该分量在所有磁场变化平方积分中的比例。三者分母和含义有区别。
- 取坐标轴与 FRC 对齐的柱坐标系，将磁场投影到径向、环向和轴向后沿方位角作傅里叶分解。主积分取半径 0.40 m 的球，轴向、径向、方位各用 64、32、128 个点。checks.csv 使用 96、48、192 个点并额外检查 2.5 cm 平滑。
- ring4_mT 及 ring4_deg 用原始网格直接求和，避免依赖柱坐标插值。采用以中平面半径 0.34 m 附近为主的有限宽度权重。角度标示其中一个波峰的位置，按 90° 为周期。幅度很小时不解释方向。
- modes.npz 保存逐帧第四分量的复数系数。pairs.csv 以各自第三版为参照，cosine 保留相位差，overlap 允许整体转动，shift_deg 为能使两者最接近的方位差。接近 1 的 cosine 表示空间分布和方位均相似，不能只看绝对幅度。
- 起步磁场变化率取磁场子步电场的负旋度。用于推进粒子的电场包含电子压强梯度。WarpX 26.10 的[磁场子步](https://github.com/BLAST-WarpX/warpx/blob/26.10/Source/FieldSolver/FiniteDifferenceSolver/HybridPICModel/HybridPICModel.cpp#L2734-L2743)向[电场计算](https://github.com/BLAST-WarpX/warpx/blob/26.10/Source/FieldSolver/FiniteDifferenceSolver/HybridPICSolveE.cpp#L1218-L1232)传入 solve_for_Faraday=true，后者在这个分支省去电子压强项。first_steps.csv 中 ratio、cosine 分别是实测与磁场子步预测的振幅比和相似度，带 ion_push 的列保留了使用粒子推进电场时的对照值。
- time_windows.csv 按每个时间段的端点振幅比取自然对数再除以时间段长度。空间形状的比较同时保留实内积和复内积模长。后者允许整体转动。shape_fraction_pct 是每帧等权、先归一再作奇异值分解后，第一种空间形状占平方范数的比例。
- interpolation.csv 使用独立坐标构造，比较方位起点移动半个采样间距以及改用三次样条插值的影响。section_*.csv 中的轴向磁场值均已扣除初始磁场及差场在同圆周上的平均值。
- natural_moments.csv 存储无外加扰动网格组、种子组在半径 0.44 m 球内扣除背景后的密度矩。先扣除质心位移。若 C 是密度加权的空间协方差，椭圆度指标为 |Cxx − Cyy + 2i Cxy| / (Cxx + Cyy)，表中 n2_abs 为无量纲值，history.csv 中 ellipse_pct 为其百分数。倾角取最小主轴与初始轴的夹角。同时保存轴向反对称的一次分量和二次分量的实部、虚部。角度不能单独证明旋转模。
- response.csv 比较同一角向分布、符号相反的两次扰动。磁场和密度都使用复数场先相减再求范数。N4_gain 是两次密度场差值的第四分量相对于其初始值的倍数。B4_response_pct 是正负磁场之差的一半相对于无扰动组初始磁场的百分比。B4_even_over_response 分子是两次平均磁场与无扰动组的差，分母是正负磁场差的一半，两者均取第四分量范数。response_phases.csv 比较余弦和正弦两种输入。response_scales.csv 用 1% 试验作参照，比较除以输入幅度后的响应。
- 本轮正式的正负扰动比较只使用平滑 64³ 的已有结果。带不同网格、体对角线的主动微扰及其他备选设置仅做过设计、静态检查或短时加载验证，见 [试验设计与范围](PLAN.md)。
- audit4.py 的 --deep 逐文件核对 SHA-256。--strict 同时核对实际计算清单和 Git 已登记的原始数据回执。两者一起运行还会复核第三版原始场。计算期间可以不带这两个选项，只登记已经完整测量的算例。
