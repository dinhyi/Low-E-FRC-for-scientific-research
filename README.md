# Low-E-FRC-for-scientific-research

**低拉长比场反位形（FRC）的三维 WarpX 工程基准与不稳定性研究平台**

> **当前正式主线版本：`v7.0.0`（光滑 SOL 柱壁 FRC 基准平台，位于 `main`）**
> - 自 `v7.0.0` 起，全部新实验（`Exp 25+`）统一基于 **[v7/baselines/](v7/baselines/README.md) 正式工程基准库**中的三组光滑刮削层（Smooth-SOL）严格二维 Grad–Shafranov 柱壁基准开展：**`V7-CW`**（近壁 0.460 m，原实验代号 `P18`）、**`V7-SW`**（标准壁 0.522 m，默认主力，原 `P15`）、**`V7-FW`**（远壁收敛 0.720 m，原 `F18`），均采用 $E=1.5,\,b=0.70$。
> - **历史 Hill 涡旋版本归档声明**：`v1–v6` 与 `Exp 01–22` 中受 Git 管理的历史代码、文档与诊断结果（27 个子树、1,786 个文件）已冻结归档于 Git 标签 **`v6.0.0`**（`da7f7a3`；GB 级原始三维场不在 Git 仓库中），永久保留为只读历史对照，不再作为后续实验的默认起点。
> - **核心入口**：[V7 正式基准库](v7/baselines/README.md) · [基准可视化解析](v7/baselines/VISUALIZATION.md) · [V7 技术报告](v7/V7_TECHNICAL_REPORT.md) · [V7 共享平台说明](v7/README.md) · [实验总索引（Exp 01–24）](experiments/README.md) · [Exp 23 二维与线性 MHD 标定](experiments/23_v7_gs_sol_linear_benchmark/README.md) · [Exp 24 超算 4 µs 三维标定](experiments/24_v7_warpx_3d_calibration/README.md) · [V4–Exp 22 历史总结报告](experiments/SUMMARY_V4_TO_EXP20.md)

---

## 一、V7 正式工程基准概览（`v7.0.0`）

V7 沿用工程暂行目标参数（纯氢工质，$R_s=0.400\ \mathrm{m}$，$E=1.500$，$n_p=2.00\times 10^{21}\ \mathrm{m}^{-3}$，$n_b/n_p=0.10$，$T_i=750\ \mathrm{eV}$，$T_e=150\ \mathrm{eV}$，轴向周期 $1.600\ \mathrm{m}$），以跨分离面积分型 $C^2$ 光滑 SOL 压力律（$b=0.70$，外侧 $\lvert J_\phi\rvert$ 10%–90% 宽度 42.8–43.1 mm $>4\Delta x$，中平面 SOL 外缘距壁 $\ge 25.8\ \mathrm{mm}$，全轴向 20 mm 保护带二维网格抽样 $\max u \le -0.826 < -0.70$）取代 Hill 涡旋分离面电流跳变，在嵌入式理想导电圆柱壁（EB PEC，零超电阻，粒子壁面镜面反射）下完成零步→400 ns→4.0 µs 全链路三维 Hybrid-PIC 标定：

| 正式基准名（实验期代号） | 工程定位 | 壁半径 $R_w$ | 加载器 / 网格 | 初始三维内部力残差 | 4 µs 磁通保持率 | 4 µs 双向 10 mm 返回（$\mathrm{d}s=2\ \mathrm{mm}$） | 4 µs 25 mm $B_{n=4}$ | 4 µs 峰值电场 / 加热 |
|---|---|---:|---|---:|---:|---:|---:|---:|
| **`V7-CW`**（原 `P18`） | 近壁磁镜 PEC | 0.460 m | `pec14` / $128^2\times 160$ | 1.365% | **99.874%** | **48 / 64** | **2.70%** | 0.1569 MV/m / +0.86% |
| **`V7-SW`**（原 `P15`） | 标准壁距 PEC（默认） | 0.522 m | `pec14` / $128^2\times 160$ | 1.357% | **99.860%** | **51 / 64** | **3.17%** | 0.1566 MV/m / +0.98% |
| **`V7-FW`**（原 `F18`） | 远壁收敛 PEC | 0.720 m | `pec7` / $176^2\times 160$ | 1.345% | **99.827%** | **49 / 64** | **3.82%** | 0.1291 MV/m / +0.80% |

与相同壁半径的历史 Hill PEC 基准（`Exp 18 / 15`：4 µs 磁通保持率 99.44%–99.55%，双向 10 mm 返回 37/64，25 mm $B_{n=4}$ 8.48%–9.44%）相比，`V7-CW` 与 `V7-SW` 的 4 µs 磁通损失分别降低 4.48 倍与 3.20 倍，25 mm 四阶磁扰动幅值分别降低 3.49 倍与 2.67 倍；跨平台参照中，`V7-FW` 在消除周期屏蔽补偿电流与外围超电阻的同时，上述三项指标亦优于周期盒 Hill `Exp 19`（99.76%，41/64，5.57%）。正式基准调用接口见 [v7/baselines/](v7/baselines/README.md)，详细推导、线性谱对照、统计口径与模型适用边界见 [V7 技术报告](v7/V7_TECHNICAL_REPORT.md)。

---

## 二、版本演进谱系（V1–V7）

| 版本 | 状态 | 核心演进内容 | 主要里程碑与文档 |
|---|---|---|---|
| **V7** | **当前主线（`v7.0.0`）** | 跨分离面 $C^2$ 光滑 SOL 严格二维 G–S + 正式基准库 `V7-CW/SW/FW` + 共享包 `v7/` + 参数化远壁加载器 `pec7` + `/dev/shm` 就地诊断 | [正式基准库](v7/baselines/README.md) · [V7 技术报告](v7/V7_TECHNICAL_REPORT.md) · [Exp 23](experiments/23_v7_gs_sol_linear_benchmark/README.md) · [Exp 24](experiments/24_v7_warpx_3d_calibration/README.md) |
| **V6** | 已归档（`v6.0.0` 冻结） | Hill 涡旋 4–8 µs 演化、压力剖面与电流展宽对照、EB PEC 2×2 因子对照、相位旋转与无方形网格 Q2 FEM 线性 MHD 验证 | [实验总索引](experiments/README.md) · [V4–Exp 22 总结](experiments/SUMMARY_V4_TO_EXP20.md) |
| **V5** | 已归档（只读） | WarpX 26.11 八卡 HIP/MPI 移植，160³ 64 PPC、0.5 ns 步长与 8 磁子步基准 | [V5 参数](v5/PARAMETERS.md) · [复现检查](v5/HIP_CHECK.md) · [结果](v5/RESULTS.md) |
| **V4** | 已归档（只读） | 网格、步长、粒子加载、轴向旋转与边界距离排查，识别方形网格 $n=4$ 起步扰动 | [V4 平台](v4/PLATFORM.md) · [报告](v4/REPORT.md) · [Linux 复现](linux_v4/RESULTS.md) |
| **V1–V3** | 已归档（只读） | 球形 Hill 平衡交错网格校正（V1）、宏粒子与速度矩校正（V2）、闭合区平滑尝试（V3） | [V1](v1/README.md) · [V2](v2/README.md) · [V3](v3/README.md) |

---

## 三、仓库目录结构

```text
simulation for scientific research/
├── README.md                              # 平台总览、当前 V7 主线与历史归档边界
├── v7/                                    # 【当前主力】V7 共享求解、线性 MHD、加载、就地诊断与轻量测试
│   ├── baselines/                         # 【正式工程基准库】V7-CW / V7-SW / V7-FW 平衡表、注册表与加载接口
│   ├── V7_TECHNICAL_REPORT.md             # V7 完整技术报告（经独立复核）
│   ├── README.md / CONTRACT.md / STORAGE.md
│   ├── pressure.py / equilibrium.py / diagnostics.py / linear.py / loading.py / analysis.py / report24.py
│   ├── hpc/                               # pec14 复用与 pec7 参数化增量加载器、统一阶段脚本
│   └── tests/                             # 21 项共享轻量化单测与反例回归（本机 warpx-env 实测约 2.5–3.0 s）
├── experiments/
│   ├── README.md                          # Exp 01–24 总索引
│   ├── 01_* 至 22_*                       # 【已冻结归档 v6.0.0】V5–V6 历史实验（只读；原始三维场不在 Git 中）
│   ├── 23_v7_gs_sol_linear_benchmark/     # V7 第一阶段：本地 135 条 G–S 与 648 主根线性 MHD 标定（原始归档保留 P18/P15/F18 代号）
│   └── 24_v7_warpx_3d_calibration/        # V7 第二阶段：超算 4 µs 三维标定（原始归档保留 P18/P15/F18 代号）
└── v1/ v2/ v3/ v4/ linux_v4/ v5/          # 【已冻结归档 v6.0.0】早期核心模块（V7 只读复用，严禁改动）
```

> **开发与存储规范**：自 V7 起，所有通用代码与正式基准均维护于 `v7/`，各实验目录禁止复制独立脚本；本地单实验目录硬上限 `< 30.00 MB`（十进制），超算重型三维场在 `/dev/shm` 内就地完成诊断并回收，不向本地或 Git 仓库提交 GB 级原始场。
