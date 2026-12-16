# Low-E-FRC-for-scientific-research
Low E FRC for scientific research, used as simulation flatform

**静态纯氢 FRC 的三维 WarpX 基准模型**

**当前版本为 v4.0.0。** 日常试验从 [低拉长比 FRC 实验平台](v4/PLATFORM.md) 开始。Hill 80³ 用于快速比较，Hill 112³ 用于检查较小的背景变化。两套基准的初始拉长比均为 1，已有结果可直接复用。完整分析见 [四次方位扰动的来源](v4/REPORT.md)、[实际算例清单](v4/RUNS.md) 和 [文件结构与复核方法](v4/README.md)。

## 从哪里开始

| 版本 | 程序与报告 | 原始三维数据 |
|---|---|---|
| 第一版 · 解析平衡与最初试跑 | [模型与运行方式](v1/README.md) · [6 组试跑结果](v1/RESULTS.md) | `v1/runs/` |
| 第一版 · 离散平衡修正和两种扰动 | [运行方式](v1/study/README.md) · [36 组算例的报告](v1/study/REPORT.md) | `v1/study/runs/` |
| 第二版 · 宏粒子数、分离面与初始速度分布 | [运行方式](v2/README.md) · [第二轮报告](v2/REPORT.md) | `v2/runs/` |
| 第三版 · 平滑分离面和高分辨率基准 | [运行方式](v3/README.md) · [第三轮报告](v3/REPORT.md) | `v3/runs/` |
| 第四版 · 低拉长比 FRC 的静态基准与四次方位扰动 | [平台说明](v4/PLATFORM.md) · [第四轮报告](v4/REPORT.md) | `v4/runs/` |

## 文件结构

```text
simulation for scientific research/
├── README.md            各版本的入口
├── v1/                  第一版程序、初始模型和验证记录
│   ├── fig/             最初试跑的图
│   ├── runs/            最初试跑的三维数据
│   └── study/           第一轮正式研究的程序说明、报告、图表和数据
├── v2/                  第二版程序、报告和数据
├── v3/                  第三版程序、报告和数据
└── v4/                  当前实验平台、报告和数据
```

## 运行与保存

- 第一版的命令在 `v1/` 内执行。第二至第四版的命令在工程根目录执行，例如 `python v4/baseline.py hill112` 可查看已有基准。
- 第二至第四版共用 `v1/` 中的平衡、读场和磁力线追踪程序。请保留四个版本的相对位置。
- Git 标签 `v1.0.0` 至 `v4.0.0` 保留当时的目录结构。历史记录中的 `hill.py`、`study/` 等现在位于 `v1/` 下。旧算例按当时的 Git 版本核验，新算例记录当前路径。
- Git 保存程序、报告、图和小型汇总表。`runs/` 内的原始三维场只保存在本机，无法通过切换 Git 版本恢复。
