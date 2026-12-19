# 静态 FRC 实验

[平台版本与共用参数](../README.md) · [V5 基准配置](../v5/PARAMETERS.md)

| 编号 | 平台及提交 | 目的 | 作业及状态 | 结论 |
|---|---|---|---|---|
| [01](01_v5_baseline_4us/README.md) | V5 Hill 160³，`b43481f` | 无扰动延长至 4.00 µs，核对三维磁力线与数值本底 | [1447582](01_v5_baseline_4us/results/jobs.csv)，已完成，32 分 21 秒 | 成功复现 1.60 µs 基准。2.171 µs 电场首次超线。暂不开展 4 µs 倾斜模实验。 |
| [02](02_v5_peripheral_hyper_resistivity_4us/README.md) | V5 Hill 160³，`b43481f` 加外围超电阻补丁 | 两档局域超电阻率，验证 4 µs 外围短波与核心变化 | [1448410、1448411](02_v5_peripheral_hyper_resistivity_4us/results/jobs.csv)，均完成 | 高档末帧外围短波降低 90.88%，但双向一格返回仅 43/64。两档均超出电场限制，暂不开展倾斜微扰。 |
| [03](03_v5_tsc_4us/README.md) | V6-a，V5 + 实验 02 高档外围耗散 | 160³ 一阶与二阶粒子形函数 4 µs 对照 | [1449658](03_v5_tsc_4us/results/jobs.csv) 已完成，68 分 41 秒 | 全程峰值 0.188 MV/m，末帧双向一格返回 54/64，磁场 n=4 达 6.04%。建议先做 4 µs 平滑分离面对照。 |
| [04](04_v6a_body_diagonal_tsc_4us/README.md) | V6-a 体对角线，基于 `791abb3` | 旋转整个平衡与外场，检验主导模是否随网格朝向变化 | [1450617](04_v6a_body_diagonal_tsc_4us/results/jobs.csv) 已完成，69 分 23 秒 | n=4 降低 83.58%，主导阶数转为 n=3。末帧一格返回 36/64，暂不作为长时基准。 |
| [05](05_v6b_smooth_tsc_4us/README.md) | V6-b，平滑 G–S 平衡，基于 `fa6b196` | 固定 z 轴与数值设置检验分离面压力过渡 | [1451220](05_v6b_smooth_tsc_4us/results/jobs.csv) 已完成，69 分 28 秒 | n=4 增至 18.87%，后期增长率 1.022 µs⁻¹，双向一格返回 17/64。建议降低 S* 做对照。 |
| [06](06_v6a_grid112_tsc_4us/README.md) | V6-a，Hill z 轴，基于 `2671f40` | 比较 112³ 与 160³ 的四阶模增长和空间结构 | [1455334](06_v6a_grid112_tsc_4us/results/jobs.csv) 已完成，28 分 06 秒 | 后期磁场增长率 1.096 和 1.017 µs⁻¹，末帧允许转动后相似度 0.981。磁通降幅 2.686% 和 0.530%，定量预测仍受网格影响。 |
| [07](07_v6a_low_density_tsc_4us/README.md) | V6-a，160³ Hill 平衡，实验 03 的低密度对照 | 将峰值与背景密度降至四分之一，S* 从 78.56 降到 39.28 | [1455369](07_v6a_low_density_tsc_4us/results/jobs.csv) 已完成，69 分 07 秒 | 4 µs 磁场四阶扰动从 6.05% 降至 3.14%，后期增长率仅降 6%。磁通降幅减小，10 mm 内返回数从 54 降至 44。 |
| [08](08_v6_pressure_profile_2d_screening/README.md) | V6，沿用 V3 二维 G–S 求解器 | 筛选压力剖面，兼顾捕获磁通和理想纯交换稳定性 | 本地 CPU 已完成，[676 组平衡](08_v6_pressure_profile_2d_screening/results/screening.csv) | A18_10 捕获磁通 103.97 mWb，受检磁面最小 D 为 +0.127，选入实验 09。 |
| [09](09_v6_a18_10_tsc_4us/README.md) | V6，A18_10，160³ TSC | 检验纯交换判据为正的平衡能否抑制三维扰动 | 零步 1457479，[1457500](09_v6_a18_10_tsc_4us/results/jobs.csv) 已完成，69 分 59 秒 | 4 µs 四阶磁扰动达 14.60%，磁通损失 23.06%，双向一格返回 27/64。 |
| [10](10_v6_mode_structure_diagnosis/README.md) | V6，实验 03、05、09 的三维场 | 比较四阶扰动的内外腿相位及极向结构 | [既有场后处理](10_v6_mode_structure_diagnosis/results/fit_means.csv) 已完成，无新增模拟作业 | A18 在 4 µs 的整体径向位移拟合度为 0.852，沿场常数拟合度为 0.131，四个受检磁面的内外腿接近反相。 |
| [11](11_v6_broad_current_screening/README.md) | V6，二维 G–S 平衡 | 筛选磁零环附近电流分布更宽的剖面 | 本地 CPU 已完成，[813 组平衡](11_v6_broad_current_screening/results/broad_screening.csv) | 分离面压力比 0.10 时，保持最小 D 为正的最低峰值为 10.915 MA/m²。放宽至 −0.454 后，R25 峰值为 8.608 MA/m²，半高全宽 175.08 mm。 |
| [12](12_v6_r25_broad_current_tsc_4us/README.md) | V6，R25_100_m450_10，160³ TSC | 验证展宽电流后四阶增长和径向极化是否减弱 | 零步 1459736，[1461026](12_v6_r25_broad_current_tsc_4us/results/jobs.csv) 已完成，69 分 50 秒 | 4 µs 磁通损失降至 4.04%，双向一格返回 23/64。相比 A18，后期四阶增长率仅降低 1.2%，径向极化仍明显。 |
| [13](13_v6_pec_e15_design/README.md) | V6，WarpX 26.11 Hybrid-PIC | 核查圆柱嵌入式理想导体边界（EB PEC），设计 E=1.5 自洽平衡 | [二维求解与源码核查](13_v6_pec_e15_design/results/equilibria.csv) 已完成，无模拟作业 | 轴向周期匹配解的壁半径为 0.521894 m，初始捕获磁通 97.573 mWb。电磁边界采用阶梯近似。 |
| [14](14_v6_pec_e15_smoke/README.md) | V6，独立加载器 `pec14`，128×128×160 TSC | 验证圆柱导体壁、粒子镜面反射与近壁沉积 | [1465721](14_v6_pec_e15_smoke/results/accounting.txt) 完成零步与 10 步检查，2 分 41 秒 | 初态与 5 ns 两帧的阶梯面切向电场及法向磁场变化均为零，粒子总数与权重守恒。 |
| [15](15_v6_pec_e15_4us/README.md) | V6，圆柱 EB PEC，壁半径 0.522 m，E=1.5 | 先检查 400 ns 近壁稳定性，再与实验 03 对照 4 µs 演化 | [1465795](15_v6_pec_e15_4us/results/gate/verdict.json) 通过，[1465863](15_v6_pec_e15_4us/results/long/verdict.json) 已完成，41 分 26 秒 | 磁通保持率 99.55%。25 mm 平滑、等阿尔芬时间窗下，四阶磁扰动 γ₄τ_A 从 1.096 降至 0.833，下降约 24%。双向 10 mm 内返回数由 54/64 降至 37/64。 |

**当前综合保持能力最优的三维基准仍是[实验 03（V6-a Hill 160³ TSC）](03_v5_tsc_4us/README.md)。** 在 4 µs 内，Hill 的捕获磁通损失为 0.53%，64 个起点中有 54 个正反双向追踪一圈后均在 10 mm 内返回。该结论限于已完成的短时对照，尚未验证数十微秒的稳定性。

实验 08–12 已完成静态压力剖面、电流展宽和模态结构的[系统对照](12_v6_r25_broad_current_tsc_4us/results/decision.csv)。实验 13–15 验证了圆柱 EB PEC 平台可完成 4 µs 模拟。联合改变壁面与拉长比后，[四阶磁扰动后期增长减慢](15_v6_pec_e15_4us/results/growth.csv)，但外层磁力线返回偏移增大。下一步拟固定 E=1.5，缩小壁距做对照。各实验报告中的后续建议反映当时的判断。

编号与目录一一对应。仓库保留报告、脚本、二维初态、图表与诊断记录。原始三维场及私有传输记录不入库。实验 15 [清理后](15_v6_pec_e15_4us/logs/cleanup.txt)，超算保留实验 03、12 和 15 的三维场。部分早期作业另有[本机归档](07_v6a_low_density_tsc_4us/STORAGE.md)。
