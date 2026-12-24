# V7 正式工程基准库（Smooth-SOL PEC Baselines）

本目录存放 V7 平台经第一阶段二维 G–S / 柱坐标线性 MHD 标定（`Exp 23`）与第二阶段超算 4.0 µs 三维 Hybrid-PIC 标定（`Exp 24`）后**正式定型的三组工程基准平衡**。自 `v7.0.0` 起，全部新实验（`Exp 25+`）统一采用正式命名引用本目录资产，不再以实验期内部代号（`P18 / P15 / F18`）作为对外接口。

## 一、正式命名与实验期代号对照

三组正式基准共用工程暂行参数：$R_s = 0.400\ \mathrm{m}$、$E = 1.500$、光滑 SOL 半宽 $b = 0.70$、$n_p = 2.00\times 10^{21}\ \mathrm{m}^{-3}$、$n_b/n_p = 0.10$（分离面 $n_s/n_p = 21.8125\%$）、$T_i = 750\ \mathrm{eV}$、$T_e = 150\ \mathrm{eV}$、轴向周期 $1.600\ \mathrm{m}$、径向圆柱 EB PEC 导电壁（零超电阻、粒子壁面镜面反射）。

| 正式基准名 | 工程定位 | 实验期代号（`Exp 23/24`） | 壁半径 $R_w$ / 壁距比 | 平衡表文件（SHA-256 前缀） | 三维加载器 / 网格 | 4.0 µs 磁通保持率 | 4.0 µs 双向 10 mm 返回 | 4.0 µs 25 mm $B_{n=4}$ |
|---|---|---|---:|---|---|---:|---:|---:|
| **`V7-CW`** | 近壁磁镜 PEC 基准 | `P18` (`P18_fixed_shaped_b70`) | 0.460 m / 1.15 | [V7-CW.npz](V7-CW.npz) (`20fbedbece71`) | `pec14` / $128^2\times 160$ | 99.874% | 48 / 64 | 2.70% |
| **`V7-SW`** *(默认主力)* | 标准壁距 PEC 基准 | `P15` (`P15_fixed_shaped_b70`) | 0.522 m / 1.30 | [V7-SW.npz](V7-SW.npz) (`d14cce1ca83e`) | `pec14` / $128^2\times 160$ | 99.860% | 51 / 64 | 3.17% |
| **`V7-FW`** | 远壁收敛 PEC 基准 | `F18` (`F18_fixed_shaped_b70`) | 0.720 m / 1.80 | [V7-FW.npz](V7-FW.npz) (`fe07fdacf972`) | `pec7` / $176^2\times 160$ | 99.827% | 49 / 64 | 3.82% |

完整标量元数据、二维平衡参数、线性 MHD 主谱与三维标定指标见 [registry.json](registry.json)；0–4.0 µs 切片演化与数值健康度图文解析见 **[可视化解析文档](VISUALIZATION.md)**；详细物理分析与适用边界见 [V7 技术报告](../V7_TECHNICAL_REPORT.md)。

## 二、标准调用方式

从仓库根目录运行（使用 `warpx-env`，开启 `-B` 避免写入字节码）：

```powershell
# 查看正式基准清单并自动校验三份 NPZ 的 SHA-256
python -B -m v7.baselines
```

```python
from v7.baselines import get_metadata, list_baselines, load_baseline, table_path

print(list_baselines())           # ('V7-CW', 'V7-SW', 'V7-FW')
meta = get_metadata('V7-SW')      # 自动兼容历史别名 'P15' -> 'V7-SW'
npz_path = table_path('V7-CW')    # 返回绝对路径并校验 SHA-256
eq = load_baseline('V7-SW')       # 直接重建二维 SOLTube 平衡对象
```

## 三、溯源与不可变性约束

- `V7-CW.npz`、`V7-SW.npz`、`V7-FW.npz` 分别与 `Exp 23` 归档目录 `results/selected/{P18,P15,F18}.npz` 逐字节一致（经 `test_baselines.py` 自动防回归校验）。
- 历史实验目录 [Exp 23](../../experiments/23_v7_gs_sol_linear_benchmark/README.md) 与 [Exp 24](../../experiments/24_v7_warpx_3d_calibration/README.md) 保持原始实验期代号与数据归档只读不动，以保证审计链路与既有 CSV/JSON 键名完全可追溯。
