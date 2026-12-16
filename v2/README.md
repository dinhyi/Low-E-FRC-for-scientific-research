# 静态 FRC 研究第二轮　版本与运行说明

[共用物理参数](../README.md#共用物理参数) · [V2 参数与改动](PARAMETERS.md) · [9 组新增计算的参数表](parameters.csv)

[本轮结论](REPORT.md)　·　[第一轮结论](../v1/study/REPORT.md)　·　[逐例参数和源代码版本](analysis/cases.csv)　·　[逐帧数据](analysis/history.csv)

## 版本和路径

本地 Git 仓库根目录为 `simulation for scientific research`。第一轮程序和数据已移入 `v1/`。本轮直接读取 `v1/study/runs/` 中的 6 组对照，原始三维场只保留一份。

```text
simulation for scientific research/
├── README.md                          工程入口
├── v1/
│   ├── hill.py、prepare.py、lattice.py   共用的连续解、输入和交错网格
│   ├── balance_scan.py、experiment.py    共用的平衡修正、原始速度配对和算例设置
│   ├── diagnose.py、plotfile.py、trace.py 场读取、物理量及磁力线追踪
│   ├── runs/、fig/、RESULTS.md          最初的基准
│   └── study/                          第一轮的 36 个算例及分析
└── v2/
    ├── README.md、REPORT.md            版本说明和本轮研究报告
    ├── cases.py、start.py              9 个新算例和独立启动入口
    ├── velocity.py、check_velocity.py   速度加载、独立校准及压力张量检查
    ├── edge_scan.py                    分离面局部静态检查
    ├── analyze.py、plots.py            逐帧复核、统计和作图
    ├── source_paths.py                 核对旧算例记录的源码与当前文件的对应关系
    ├── inventory.py                    逐文件重算本地原始数据校验值
    ├── analysis/
    │   ├── cases.csv、inventory.json    各算例路径、源码、物理设置和文件校验值
    │   ├── history.csv、comparison.csv  全时序和选定时刻的观测量
    │   ├── verification.json           核查汇总
    │   ├── edge_*.csv                  分离面各方向、体积积分和加密复核
    │   └── electric.csv、velocity.csv   欧姆电场偏差和离子速度统计
    ├── fig/                            报告配图
    ├── runs/                           本轮原始场、日志及输入，未加入 Git
    ├── logs/                           各批次标准输出，未加入 Git
    └── tmp/                            图像检查用的小图，未加入 Git
```

| 版本或提交 | 内容 |
|---|---|
| `v1.0.0` | 研究基准，含第一轮报告和原始 36 例清单 |
| `3e75433` | 新增独立的 v2 运行程序、速度修正和分离面检查 |
| `3625abf` | 扩展算例列表，增加每格 128 个宏粒子的对照 |
| `7fe9ed2` | 为 96³、每格 64 个宏粒子的联合计算增加分块加载 |
| `v2.0.0` | 本轮结果、分析程序、图和清单 |

每个新算例在启动时记录实际用到的源文件散列值。分析程序使用 Git 中的文件内容匹配启动版本。不同提交在本轮中属于同一组研究，前面启动的作业不会自动改用后续代码。完整原始输出由 [校验清单](analysis/inventory.json) 单独覆盖，Git 历史和校验值都不能代替原始数据备份。

## 读数据与复核

在工程根目录运行以下 PowerShell 命令。直接运行某个算例的 inputs 会缺失初始质子和交错场，须使用 Python 入口。以下检查不调度超算。

```powershell
$py = 'F:/miniconda3/envs/warpx-env/python.exe'
$env:PATH = 'F:/miniconda3/envs/warpx-env/Library/bin;F:/miniconda3/envs/warpx-env;' + $env:PATH
$env:PYTHONUTF8 = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '6'
$env:OMP_WAIT_POLICY = 'PASSIVE'
git status --short
git log --oneline --decorate -6
git diff --stat v1.0.0 v2.0.0
& $py v2/start.py
& $py v2/inventory.py
```

无参数的 start.py 只列出清单与完成标志。inventory.py 默认只读，会重新计算全部 9 个新算例中每个文件的 SHA-256，再按相对路径排序合并，和原始清单比较。首次登记使用的 `--create` 遇到已有清单会拒绝覆盖。

以下命令依次复算静态分离面、速度分布、已有三维场和配图。会更新同名分析表和图片，原始三维场保持不变。

```powershell
& $py v2/edge_scan.py
& $py v2/check_velocity.py --calibrate
& $py v2/analyze.py
& $py v2/plots.py
```

`analyze.py` 同时读取第一轮的 free、free_s53、correct40、correct48、correct64、correct80。Git 仓库须保留完整历史，方可按源文件散列核对早期作业。原始场不在 Git 中，仅克隆代码时无法复算原有观测值。可直接从已有的 CSV 和报告了解结果。

## 重新计算

用 `& $py v2/start.py grid96_p64_s17_matched` 启动联合试验。多组名字用空格分隔，程序依次运行，每组在独立进程内启动 WarpX，输出目录已存在时拒绝覆盖。这里已保存正式输出，因此原地重复执行同名试验会被阻止。要做新研究，另建版本目录和算例名，并在新目录记录实际源文件及输入。不要通过移动或删除旧算例解决重名。

- `grid40_p64_s17` 表示 40³ 网格、每格 64 个宏粒子、随机种子 17。后缀 `_matched` 表示每格速度协方差已校正，未加后缀时采用上一轮的正反速度配对。
- 40³ 上每格 16 个宏粒子的对照直接读取第一轮数据。每格 128 个宏粒子仅到 600 ns。其余 40³ 组到 1,600 ns。96³ 和 112³ 试验到 120 ns。
- 每个算例的 `parameters.json` 记录参数与程序散列，`loading.json` 记录实际加载值，`execution.json` 记录解释器、用时及退出码，`metrics.csv` 和 `lines.json` 分别记录时间曲线与磁力线检查。`complete.json` 在执行和初步验证均通过后才生成。
- 核对速度加载方式时请看 `parameters.json` 顶层的 `velocity_method`。其中 `matched` 和 `paired` 都保留正反配对，所以内层 `case.loading` 在两种情况下均为 `paired`。每格协方差校正只用于前者。
- 原始场放在 `fields/stepNNNNNN/`，每 20 ns 记录一次。运行环境为本机双精度 CPU 版 PyWarpX，所有新算例均无外加扰动。
