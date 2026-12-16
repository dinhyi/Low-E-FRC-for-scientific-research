# 第四轮三维算例目录

[返回工程说明](README.md)　·　[输入和输出核验记录](analysis/audit.json)　·　[分因素比较](analysis/factor_effects.csv)

收录已结束、完成三维数据检查且已复算方位分量的 28 组第四版计算，共 49,600 个主步，保留 27.49 GB 本地数据。另列第三版两组参照。各组均为 0–1.60 µs，每 20 ns 一帧，含初始帧共 81 帧。

单击算例名查看输入、网格和源文件散列。单击幅度查看每帧的结果，单击运行版本号查看对应运行记录。格距用 mm，主步长和单个磁场子步的单位均为 ns。末帧幅度指相对初始场的第四方位分量，诊断平滑宽度 5 cm。

带 wide 的对照在原 64³ 网格外补充背景，保持 25 mm 格距，实际总网格为 80³。参数文件中 trial.method 和 loading.json 确定实际加载方式。继承的 case.loading 字段仅描述底层正反速度配对。

## 平滑平衡

| 算例 | 对照内容 | 网格 | 格距 | 每格宏粒子 | 主步 / 磁步 | 末帧幅度 | 线程 | 运行版本 |
|---|---|---:|---:|---:|---:|---:|---:|---|
| [smooth96_1600](../v3/runs/smooth96_1600/parameters.json) | 第三版基准 | 96³ | 16.67 | 64 | 1 / 0.25 | [3.6156%](analysis/smooth96_1600/history.csv) | 10 | [0af14b1](../v3/analysis/archive.json) |
| [smooth64](runs/smooth64/parameters.json) | 网格加密对照 | 64³ | 25.00 | 64 | 1 / 0.25 | [5.1124%](analysis/smooth64/history.csv) | 10 | [ddb7ae8](runs/smooth64/execution.json) |
| [smooth80](runs/smooth80/parameters.json) | 网格加密对照 | 80³ | 20.00 | 64 | 1 / 0.25 | [4.0403%](analysis/smooth80/history.csv) | 10 | [d2f1b6b](runs/smooth80/execution.json) |
| [smooth112](runs/smooth112/parameters.json) | 网格加密对照 | 112³ | 14.29 | 64 | 1 / 0.25 | [2.8883%](analysis/smooth112/history.csv) | 10 | [559aba3](runs/smooth112/execution.json) |
| [smooth_half](runs/smooth_half/parameters.json) | 主步和磁步同时减半 | 96³ | 16.67 | 64 | 0.5 / 0.125 | [3.5988%](analysis/smooth_half/history.csv) | 10 | [ffebbad](runs/smooth_half/execution.json) |
| [smooth_half_2](runs/smooth_half_2/parameters.json) | 仅主步减半 | 96³ | 16.67 | 64 | 0.5 / 0.25 | [3.5992%](analysis/smooth_half_2/history.csv) | 10 | [2cce2a1](runs/smooth_half_2/execution.json) |
| [smooth_seed53](runs/smooth_seed53/parameters.json) | 改速度种子为 53 | 96³ | 16.67 | 64 | 1 / 0.25 | [3.4769%](analysis/smooth_seed53/history.csv) | 10 | [274b2d1](runs/smooth_seed53/execution.json) |
| [smooth_seed101](runs/smooth_seed101/parameters.json) | 改速度种子为 101 | 96³ | 16.67 | 64 | 1 / 0.25 | [3.6079%](analysis/smooth_seed101/history.csv) | 8 | [4171869](runs/smooth_seed101/execution.json) |
| [smooth_paired](runs/smooth_paired/parameters.json) | 速度只配对 | 96³ | 16.67 | 64 | 1 / 0.25 | [3.4536%](analysis/smooth_paired/history.csv) | 8 | [27ebdc1](runs/smooth_paired/execution.json) |
| [smooth_jitter](runs/smooth_jitter/parameters.json) | 位置种子 32452843 | 96³ | 16.67 | 64 | 1 / 0.25 | [3.0131%](analysis/smooth_jitter/history.csv) | 8 | [274b2d1](runs/smooth_jitter/execution.json) |
| [smooth64_body](runs/smooth64_body/parameters.json) | 平衡轴转向体对角线 | 64³ | 25.00 | 64 | 1 / 0.25 | [0.3967%](analysis/smooth64_body/history.csv) | 6 | [1612085](runs/smooth64_body/execution.json) |
| [smooth80_body](runs/smooth80_body/parameters.json) | 平衡轴转向体对角线 | 80³ | 20.00 | 64 | 1 / 0.25 | [0.2573%](analysis/smooth80_body/history.csv) | 8 | [6bfa103](runs/smooth80_body/execution.json) |
| [smooth64_wide](runs/smooth64_wide/parameters.json) | 网格轴，边界外移 | 80³ | 25.00 | 64 | 1 / 0.25 | [5.1282%](analysis/smooth64_wide/history.csv) | 8 | [01cd6b6](runs/smooth64_wide/execution.json) |
| [smooth64_body_wide](runs/smooth64_body_wide/parameters.json) | 体对角线，边界外移 | 80³ | 25.00 | 64 | 1 / 0.25 | [0.4044%](analysis/smooth64_body_wide/history.csv) | 8 | [a4b5ea7](runs/smooth64_body_wide/execution.json) |
| [smooth64_sin_plus](runs/smooth64_sin_plus/parameters.json) | 密度微扰 +1% · 正弦 | 64³ | 25.00 | 64 | 1 / 0.25 | [4.9658%](analysis/smooth64_sin_plus/history.csv) | 8 | [ea69c13](runs/smooth64_sin_plus/execution.json) |
| [smooth64_sin_minus](runs/smooth64_sin_minus/parameters.json) | 密度微扰 −1% · 正弦 | 64³ | 25.00 | 64 | 1 / 0.25 | [5.2559%](analysis/smooth64_sin_minus/history.csv) | 8 | [fd2116c](runs/smooth64_sin_minus/execution.json) |
| [smooth64_cos_plus](runs/smooth64_cos_plus/parameters.json) | 密度微扰 +1% · 余弦 | 64³ | 25.00 | 64 | 1 / 0.25 | [5.0684%](analysis/smooth64_cos_plus/history.csv) | 8 | [fd2116c](runs/smooth64_cos_plus/execution.json) |
| [smooth64_cos_minus](runs/smooth64_cos_minus/parameters.json) | 密度微扰 −1% · 余弦 | 64³ | 25.00 | 64 | 1 / 0.25 | [5.1484%](analysis/smooth64_cos_minus/history.csv) | 8 | [a9d33eb](runs/smooth64_cos_minus/execution.json) |
| [smooth64_sin_half_plus](runs/smooth64_sin_half_plus/parameters.json) | 密度微扰 +0.5% · 正弦 | 64³ | 25.00 | 64 | 1 / 0.25 | [5.0297%](analysis/smooth64_sin_half_plus/history.csv) | 8 | [a9d33eb](runs/smooth64_sin_half_plus/execution.json) |
| [smooth64_sin_half_minus](runs/smooth64_sin_half_minus/parameters.json) | 密度微扰 −0.5% · 正弦 | 64³ | 25.00 | 64 | 1 / 0.25 | [5.2043%](analysis/smooth64_sin_half_minus/history.csv) | 8 | [4171869](runs/smooth64_sin_half_minus/execution.json) |

## Hill 基准

| 算例 | 对照内容 | 网格 | 格距 | 每格宏粒子 | 主步 / 磁步 | 末帧幅度 | 线程 | 运行版本 |
|---|---|---:|---:|---:|---:|---:|---:|---|
| [hill96_1600](../v3/runs/hill96_1600/parameters.json) | 第三版基准 | 96³ | 16.67 | 64 | 1 / 0.25 | [1.9711%](analysis/hill96_1600/history.csv) | 10 | [0af14b1](../v3/analysis/archive.json) |
| [hill64](runs/hill64/parameters.json) | 网格加密对照 | 64³ | 25.00 | 64 | 1 / 0.25 | [3.7437%](analysis/hill64/history.csv) | 10 | [ef9cdba](runs/hill64/execution.json) |
| [hill80](runs/hill80/parameters.json) | 网格加密对照 | 80³ | 20.00 | 64 | 1 / 0.25 | [2.5156%](analysis/hill80/history.csv) | 10 | [bb28c3f](runs/hill80/execution.json) |
| [hill112](runs/hill112/parameters.json) | 网格加密对照 | 112³ | 14.29 | 64 | 1 / 0.25 | [1.5672%](analysis/hill112/history.csv) | 10 | [ea69c13](runs/hill112/execution.json) |
| [hill_half](runs/hill_half/parameters.json) | 主步和磁步同时减半 | 96³ | 16.67 | 64 | 0.5 / 0.125 | [2.0154%](analysis/hill_half/history.csv) | 10 | [5045943](runs/hill_half/execution.json) |
| [hill_seed53](runs/hill_seed53/parameters.json) | 改速度种子为 53 | 96³ | 16.67 | 64 | 1 / 0.25 | [1.9817%](analysis/hill_seed53/history.csv) | 10 | [27ebdc1](runs/hill_seed53/execution.json) |
| [hill_seed101](runs/hill_seed101/parameters.json) | 改速度种子为 101 | 96³ | 16.67 | 64 | 1 / 0.25 | [1.9004%](analysis/hill_seed101/history.csv) | 8 | [5045943](runs/hill_seed101/execution.json) |
| [hill_paired](runs/hill_paired/parameters.json) | 速度只配对 | 96³ | 16.67 | 64 | 1 / 0.25 | [1.8232%](analysis/hill_paired/history.csv) | 8 | [731d456](runs/hill_paired/execution.json) |
| [hill_jitter](runs/hill_jitter/parameters.json) | 位置种子 32452843 | 96³ | 16.67 | 64 | 1 / 0.25 | [1.6757%](analysis/hill_jitter/history.csv) | 8 | [274b2d1](runs/hill_jitter/execution.json) |
| [hill64_body](runs/hill64_body/parameters.json) | 平衡轴转向体对角线 | 64³ | 25.00 | 64 | 1 / 0.25 | [0.4426%](analysis/hill64_body/history.csv) | 6 | [d2f1b6b](runs/hill64_body/execution.json) |

## 其他复核

- [十组 2 ns 起步试验](analysis/first_steps.csv)与[实际加载记录](analysis/first_steps.json)。
- [附加加载与不同线程的短试验](analysis/loading_checks/)。
- [实际磁场子步和空间离散项的推导](ORIGIN.md)。

短试验只保留校验结果，不计入本表的完整演化次数。原始数据由本机保存，Git 中的相对路径需要配合同一份本地工程使用。
