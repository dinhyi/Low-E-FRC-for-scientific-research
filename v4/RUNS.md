# 第四轮三维算例目录

[V4 参数与改动](PARAMETERS.md) · [28 组参数表](parameters.csv) · [V3 两组参照](../v3/parameters.csv) · [运行说明](README.md) · [分因素比较](analysis/factor_effects.csv)

收录已结束、完成三维数据检查且已复算方位分量的 28 组第四版计算，共 49,600 个主步，保留 27.49 GB 本地数据。另列第三版两组参照。各组均为 0–1.60 µs，每 20 ns 一帧，含初始帧共 81 帧。

单击算例名可查看该组参数，单击幅度可查看每帧的结果，单击版本号可查看当时使用的代码。格距用 mm，主步长和单个磁场子步的单位均为 ns。末帧幅度指相对初始场的第四方位分量，诊断平滑宽度 5 cm。

带 wide 的对照在原 64³ 网格外补充背景，保持 25 mm 格距，实际总网格为 80³。参数文件中 trial.method 和 loading.json 确定实际加载方式。继承的 case.loading 字段仅描述底层正反速度配对。

## 平滑平衡

| 算例 | 对照内容 | 网格 | 格距 | 每格宏粒子 | 主步 / 磁步 | 末帧幅度 | 线程 | 运行版本 |
|---|---|---:|---:|---:|---:|---:|---:|---|
| [smooth96_1600](../v3/analysis/archive.json#L114) | 第三版基准 | 96³ | 16.67 | 64 | 1 / 0.25 | [3.6156%](analysis/smooth96_1600/history.csv) | 10 | [0af14b1](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/0af14b1) |
| [smooth64](analysis/audit.json#L6) | 网格加密对照 | 64³ | 25.00 | 64 | 1 / 0.25 | [5.1124%](analysis/smooth64/history.csv) | 10 | [ddb7ae8](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/ddb7ae8880046e518591a5bc520936771a595606) |
| [smooth80](analysis/audit.json#L105) | 网格加密对照 | 80³ | 20.00 | 64 | 1 / 0.25 | [4.0403%](analysis/smooth80/history.csv) | 10 | [d2f1b6b](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/d2f1b6b5629f8e1733609140dceda85c32f395ea) |
| [smooth112](analysis/audit.json#L204) | 网格加密对照 | 112³ | 14.29 | 64 | 1 / 0.25 | [2.8883%](analysis/smooth112/history.csv) | 10 | [559aba3](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/559aba3e512f609bba4072863b51e193563c5248) |
| [smooth_half](analysis/audit.json#L303) | 主步和磁步同时减半 | 96³ | 16.67 | 64 | 0.5 / 0.125 | [3.5988%](analysis/smooth_half/history.csv) | 10 | [ffebbad](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/ffebbad4a2b98bfc6a3aeb6dec1a48d7db10bbf9) |
| [smooth_half_2](analysis/audit.json#L405) | 仅主步减半 | 96³ | 16.67 | 64 | 0.5 / 0.25 | [3.5992%](analysis/smooth_half_2/history.csv) | 10 | [2cce2a1](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/2cce2a1a4e9f7de4ccb3d4fdf17004a9be806354) |
| [smooth_seed53](analysis/audit.json#L508) | 改速度种子为 53 | 96³ | 16.67 | 64 | 1 / 0.25 | [3.4769%](analysis/smooth_seed53/history.csv) | 10 | [274b2d1](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/274b2d1b0ecd7455fff7fe0dbbc749072aa45ce1) |
| [smooth_seed101](analysis/audit.json#L607) | 改速度种子为 101 | 96³ | 16.67 | 64 | 1 / 0.25 | [3.6079%](analysis/smooth_seed101/history.csv) | 8 | [4171869](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/41718697310392ebbaf71477f1638a43e026dd7f) |
| [smooth_paired](analysis/audit.json#L706) | 速度只配对 | 96³ | 16.67 | 64 | 1 / 0.25 | [3.4536%](analysis/smooth_paired/history.csv) | 8 | [27ebdc1](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/27ebdc157a0be65d59e7a64bd03c1474caf9b447) |
| [smooth_jitter](analysis/audit.json#L795) | 位置种子 32452843 | 96³ | 16.67 | 64 | 1 / 0.25 | [3.0131%](analysis/smooth_jitter/history.csv) | 8 | [274b2d1](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/274b2d1b0ecd7455fff7fe0dbbc749072aa45ce1) |
| [smooth64_body](analysis/audit.json#L1613) | 平衡轴转向体对角线 | 64³ | 25.00 | 64 | 1 / 0.25 | [0.3967%](analysis/smooth64_body/history.csv) | 6 | [1612085](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/1612085f1c121bafa252038674c19147070f42d6) |
| [smooth80_body](analysis/audit.json#L1730) | 平衡轴转向体对角线 | 80³ | 20.00 | 64 | 1 / 0.25 | [0.2573%](analysis/smooth80_body/history.csv) | 8 | [6bfa103](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/6bfa103d0aedb94723892f68b7608cb286adbd38) |
| [smooth64_wide](analysis/audit.json#L1956) | 网格轴，边界外移 | 80³ | 25.00 | 64 | 1 / 0.25 | [5.1282%](analysis/smooth64_wide/history.csv) | 8 | [01cd6b6](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/01cd6b6e817f8763078834a90af99a8807b21c05) |
| [smooth64_body_wide](analysis/audit.json#L2075) | 体对角线，边界外移 | 80³ | 25.00 | 64 | 1 / 0.25 | [0.4044%](analysis/smooth64_body_wide/history.csv) | 8 | [a4b5ea7](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/a4b5ea7e440101929de0a2bdc5342c6d53575a45) |
| [smooth64_sin_plus](analysis/audit.json#L2211) | 密度微扰 +1% · 正弦 | 64³ | 25.00 | 64 | 1 / 0.25 | [4.9658%](analysis/smooth64_sin_plus/history.csv) | 8 | [ea69c13](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/ea69c1379c6c57febffd6e97bfce7f922cb7f97c) |
| [smooth64_sin_minus](analysis/audit.json#L2319) | 密度微扰 −1% · 正弦 | 64³ | 25.00 | 64 | 1 / 0.25 | [5.2559%](analysis/smooth64_sin_minus/history.csv) | 8 | [fd2116c](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/fd2116c6c77fe4d63565f7c9247cf288b18c6929) |
| [smooth64_cos_plus](analysis/audit.json#L2427) | 密度微扰 +1% · 余弦 | 64³ | 25.00 | 64 | 1 / 0.25 | [5.0684%](analysis/smooth64_cos_plus/history.csv) | 8 | [fd2116c](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/fd2116c6c77fe4d63565f7c9247cf288b18c6929) |
| [smooth64_cos_minus](analysis/audit.json#L2535) | 密度微扰 −1% · 余弦 | 64³ | 25.00 | 64 | 1 / 0.25 | [5.1484%](analysis/smooth64_cos_minus/history.csv) | 8 | [a9d33eb](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/a9d33eb4a22291d42fc5b943508437929704f818) |
| [smooth64_sin_half_plus](analysis/audit.json#L2643) | 密度微扰 +0.5% · 正弦 | 64³ | 25.00 | 64 | 1 / 0.25 | [5.0297%](analysis/smooth64_sin_half_plus/history.csv) | 8 | [a9d33eb](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/a9d33eb4a22291d42fc5b943508437929704f818) |
| [smooth64_sin_half_minus](analysis/audit.json#L2751) | 密度微扰 −0.5% · 正弦 | 64³ | 25.00 | 64 | 1 / 0.25 | [5.2043%](analysis/smooth64_sin_half_minus/history.csv) | 8 | [4171869](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/41718697310392ebbaf71477f1638a43e026dd7f) |

## Hill 基准

| 算例 | 对照内容 | 网格 | 格距 | 每格宏粒子 | 主步 / 磁步 | 末帧幅度 | 线程 | 运行版本 |
|---|---|---:|---:|---:|---:|---:|---:|---|
| [hill96_1600](../v3/analysis/archive.json#L2) | 第三版基准 | 96³ | 16.67 | 64 | 1 / 0.25 | [1.9711%](analysis/hill96_1600/history.csv) | 10 | [0af14b1](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/0af14b1) |
| [hill64](analysis/audit.json#L893) | 网格加密对照 | 64³ | 25.00 | 64 | 1 / 0.25 | [3.7437%](analysis/hill64/history.csv) | 10 | [ef9cdba](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/ef9cdbac7411b1df58735fe4e27887edbdd5641a) |
| [hill80](analysis/audit.json#L984) | 网格加密对照 | 80³ | 20.00 | 64 | 1 / 0.25 | [2.5156%](analysis/hill80/history.csv) | 10 | [bb28c3f](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/bb28c3fc9fec188247bed0afacfa581ae06da9bf) |
| [hill112](analysis/audit.json#L1075) | 网格加密对照 | 112³ | 14.29 | 64 | 1 / 0.25 | [1.5672%](analysis/hill112/history.csv) | 10 | [ea69c13](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/ea69c1379c6c57febffd6e97bfce7f922cb7f97c) |
| [hill_half](analysis/audit.json#L1166) | 主步和磁步同时减半 | 96³ | 16.67 | 64 | 0.5 / 0.125 | [2.0154%](analysis/hill_half/history.csv) | 10 | [5045943](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/504594332eab42d9fd5562369047a87374f9a1bc) |
| [hill_seed53](analysis/audit.json#L1260) | 改速度种子为 53 | 96³ | 16.67 | 64 | 1 / 0.25 | [1.9817%](analysis/hill_seed53/history.csv) | 10 | [27ebdc1](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/27ebdc157a0be65d59e7a64bd03c1474caf9b447) |
| [hill_seed101](analysis/audit.json#L1351) | 改速度种子为 101 | 96³ | 16.67 | 64 | 1 / 0.25 | [1.9004%](analysis/hill_seed101/history.csv) | 8 | [5045943](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/504594332eab42d9fd5562369047a87374f9a1bc) |
| [hill_paired](analysis/audit.json#L1442) | 速度只配对 | 96³ | 16.67 | 64 | 1 / 0.25 | [1.8232%](analysis/hill_paired/history.csv) | 8 | [731d456](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/731d456767b58269683038c112b9e5ed3b3e77fd) |
| [hill_jitter](analysis/audit.json#L1523) | 位置种子 32452843 | 96³ | 16.67 | 64 | 1 / 0.25 | [1.6757%](analysis/hill_jitter/history.csv) | 8 | [274b2d1](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/274b2d1b0ecd7455fff7fe0dbbc749072aa45ce1) |
| [hill64_body](analysis/audit.json#L1847) | 平衡轴转向体对角线 | 64³ | 25.00 | 64 | 1 / 0.25 | [0.4426%](analysis/hill64_body/history.csv) | 6 | [d2f1b6b](https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/d2f1b6b5629f8e1733609140dceda85c32f395ea) |

## 其他复核

- [十组 2 ns 起步试验](analysis/first_steps.csv)与[实际加载记录](analysis/first_steps.json)。
- [附加加载与不同线程的短试验](analysis/loading_checks/)。
- [实际磁场子步和空间离散项的推导](ORIGIN.md)。

短试验只保留校验结果，不计入本表的完整演化次数。各版本本机目录的 `runs/<算例名>/` 下保留 `parameters.json`、`inputs` 和 `execution.json`。
