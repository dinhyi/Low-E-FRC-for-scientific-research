# Linux 版 V4　Hill 112³ 跨平台一致性检查

[共用物理参数](../README.md#共用物理参数) · [本次参数与比较方法](PARAMETERS.md) · [参数表](parameters.csv) · [Windows V4](../v4/README.md)

**[实测结果](RESULTS.md)**　超算作业 1438467 已完成并通过，耗时 9 分 30 秒。七帧场数据、逐步粒子与电磁场记录均与 Windows V4 一致。

本目录只负责重现 V4 高分辨率基准的前 0.12 µs。比较用的 Windows 七帧数据已经整理在 `reference/` 中，复现时不需要把原来所有的大文件搬到超算。

## 文件结构

```text
linux_v4/
├── README.md、PARAMETERS.md、parameters.csv
├── RESULTS.md、results/       实测结论、七帧对照和连续诊断记录
├── inputs                    从 V4 的 Hill 112³ 输入修改终止步数
├── replay.py                 使用 V4 的场和粒子加载程序
├── compare.py                对照七帧结果并记录超差项目
├── check_diagnostics.py      在本机对照粒子数、权重、能量和电磁场极值
├── reference/
│   ├── hill112.json          初始加载统计和各帧诊断值
│   └── hill112.npz           分块平均值及四次方位扰动复系数
├── linux-64.lock             Linux 环境的软件版本及构建号
├── package.py                只打包必要源码、输入和小型参照数据
├── submit.sbatch             超算提交脚本
└── runs/                     本机临时文件、传输记录和数据，不进入 Git
```

## 复核与复现

在工程根目录使用安装了 PyWarpX 26.10 的 Python。第一条命令核对程序和输入，第二条命令需要本机 V4 的原始资料，只检查比较算法，第三条命令生成 `linux_v4/runs/hill112.tgz`。

```bash
python linux_v4/replay.py --check
python linux_v4/compare.py --self-test
python linux_v4/package.py
```

本次超算工作目录为 `$HOME/low_e_frc/linux_v4`。在空目录展开程序包后，`v1/` 至 `v4/` 仅含依赖的源代码，`linux_v4/` 含本次程序。环境装在同级的 `env/`。本次采用离线安装。其他可以联网的 Linux 主机可在解包目录使用 `conda create -p "$PWD/env" --file linux_v4/linux-64.lock` 重建环境。

下列命令用于**另行复现**。每次 `sbatch` 都会新增一次计算。只查看现有结果时无需重新提交。

```bash
cd "$HOME/low_e_frc/linux_v4"
env/bin/python -B linux_v4/replay.py --check
sbatch --parsable linux_v4/submit.sbatch
```

每次作业写到 `runs/job-作业号/`。`run/fields/` 保存七帧三维场，`run/diags/` 保存粒子数、能量和场极值。`results/metrics.csv` 给出本次值、V4 值和差值，`results/summary.json` 给出判定、容差和每项的最大差值。作业完成后应同时核对 Slurm 状态、`passed` 与 `self_test`，正式对照应分别为 `COMPLETED`、`true` 与 `false`。

直接运行 WarpX 可执行文件读取 `inputs` 会缺少 Python 回调加载的初始场和粒子。请使用 `replay.py`。

本次已将超算的 `count.txt`、`energy.txt`、`extrema.txt` 放在 `linux_v4/results/`。在工程根目录运行以下命令可将它们与本机 V4 原始记录再次对照。

```bash
python linux_v4/check_diagnostics.py linux_v4/results --out linux_v4/diagnostics_local.csv
```

粒子数、权重和场极值核对第 0 至 120 步的每一行，能量按原有输出间隔核对 7 行。粒子数必须完全相同。误差上限见程序中的 `CHECKS`。
