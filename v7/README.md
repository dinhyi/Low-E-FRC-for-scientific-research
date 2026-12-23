# V7 · 光滑 SOL 柱壁 FRC 基准

从仓库根目录运行。需要 Python ≥3.11、NumPy、SciPy 和 Matplotlib。目标环境为 warpx-env，版本依次为 3.11.10、2.4.6、1.17.1、3.10.6。审计需要 Git 和本地 v6.0.0 标签。保留断言并用 -B 禁止写入历史目录的字节码。没有需要安装到历史环境的新包。

## 初次运行

```powershell
python -B -m unittest discover -s v7/tests -p "test_*.py" -v
python -B -m v7 legacy --experiment 23
python -B -m v7 equilibrium --experiment 23 --only-coarse
python -B -m v7 equilibrium --experiment 23
python -B -m v7 linear --experiment 23
python -B -m v7 compare --experiment 23
python -B -m v7 plot --experiment 23
python -B -m v7 audit --experiment 23
```

先核对 legacy.csv 的 36 个量和粗筛的失败原因，再运行正式扫描。用户可按构型分批，重复指定的构型会替换该构型已有记录，其他构型保留。线性程序单进程、BLAS 单线程，各平衡结束后更新标量表。部分扫描完成时不应将整套结果定版。计时从每个平衡的终端行读取，当前没有本机实测耗时。

```powershell
python -B -m v7 equilibrium --experiment 23 --cases P15,P18 --only-coarse
python -B -m v7 linear --experiment 23 --cases P18 --n-fem 16 --closures std
python -B -m v7 linear --experiment 23 --cases P18 --closures std eff
```

线性覆盖参数直接作用于该批次的主表。非标准主网格只跑单层。覆盖闭合会对本批次所有通过二维门槛的模型计算指定闭合。试跑后用默认 linear 重跑正式扫描，再做 compare、plot 和 audit。--only-coarse 单独写 results/coarse，不能作为 linear 输入。请勿并行调用多个写入器。

## 模块与复用边界

| 模块 | 公共入口与依赖 |
|---|---|
| cases / pressure | load、matrix、gs_reasons、mhd_reasons 和 law_for，统一配置、门控及工程常数 |
| legacy | module 按文件白名单装入旧定义，bind 为函数创建独立全局命名空间。只在串行程序中使用 |
| equilibrium | solve、encode_npz、load_npz。Exp 13 scripts/design.py 第 13–104 行的 Tube、Exp 16 scripts/solve16.py 第 38–57 行的无调形迭代、Exp 17 和 18 scripts/solve.py 第 10–20 行的齐次调形 |
| diagnostics | diagnose、wall_guard、exchange_tables。复用 Exp 08 scripts/gs.py 第 156–162 行的五点差分和 Tube.volume |
| linear | V7Equilibrium、iter_modes。Exp 22 scripts/equilibria.py 第 121–196 行、fem.py 第 86–209、224–247 行、energy.py 第 29–79 行和 validate.py 第 62–66 行。compare.py 第 47–129 行提供模板投影 |
| loading | build_small_box、build、verify_density、verify_warpx。Exp 18 scripts/load14.py 第 16–37、116–130 行和 Exp 03 scripts/tsc.py 第 51–56 行 |
| workflow / report / plot / storage | 分批扫描、同口径配对、出版图、原子写入与历史审计。Exp 23 只提供声明和说明 |

Exp 22 的 secondary.py 第 9–53 行把读模态、次根检测与磁盘写入放在一个 main 内。V7 从该模块取稀疏分解及本征求解函数，沿用阈值与正交性检查，直接使用当前已约化的矩阵。波导测试替换 validate.dispersion 的表格输出函数。所有历史 main、绘图和写盘入口均保持关闭。

详见 [数据与物理契约](CONTRACT.md)、[资源红线](STORAGE.md)、[实验声明](../experiments/23_v7_gs_sol_linear_benchmark/README.md) 和 [第二阶段模板](hpc/README.md)。
