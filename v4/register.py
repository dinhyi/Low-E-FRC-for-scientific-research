"""Refresh a human-readable run directory only from completed and audited data."""
import json

from cases4 import OUT,ROOT,HERE
from extensions import plan
from data import directory,read,file_hash
from compare4 import rows


def description(t):
    basic = dict(v3="第三版基准", grid="网格加密对照", time="主步和磁步同时减半",
             time_fixed_magnetic="仅主步减半", seed=f"改速度种子为 {t.seed}",
             velocity="速度只配对",position="位置种子 32452843",orientation="平衡轴转向体对角线",
             threads="原始参数不变，改用 8 线程",position_seed="位置种子 49979687",
             spacing="规则位置增大间距",particle_number="沿用 96³ 的粒子位置和速度")
    if t.factor=="boundary":
        tag = "网格轴" if t.orientation=="z" else "体对角线"
        return tag+"，边界外移"
    if t.factor=="controlled_n4":
        wave = "正弦" if t.wave=="sin" else "余弦"
        sign = "+" if t.sign>0 else "−"
        axis = "沿体对角线，" if getattr(t,"orientation","z")=="body" else ""
        return axis+f"密度微扰 {sign}{t.amplitude*100:g}% · {wave}"
    return basic[t.factor]


def parameter_links(relative, records):
    """Index the named records in the versioned JSON so GitHub can open each case."""
    keys = {json.dumps(name) + ":": name for name in records}
    links = {}
    for number, line in enumerate((HERE / relative).read_text(encoding="utf8").splitlines(), 1):
        key = line.strip().removesuffix("{").rstrip()
        if key in keys:
            name = keys[key]
            if name in links:
                raise ValueError(f"Duplicate record for {name} in {relative}")
            links[name] = f"{relative}#L{number}"
    if links.keys() != records.keys():
        raise ValueError(f"Missing records in {relative}: {records.keys() - links.keys()}")
    return links


def render_directory(audit, sources):
    table = {r["case"]:r for r in rows(OUT/"comparison.csv")}
    links = parameter_links("analysis/audit.json", audit["runs"])
    links.update(parameter_links("../v3/analysis/archive.json", sources))
    records = list(audit["runs"].keys())
    names = records+list(sources)
    if set(table)!=set(names):
        raise ArithmeticError("Run comparison and audit disagree")
    data = [t for t in plan().values() if t.name in names]
    if len(data) != len(names):
        raise ValueError("The plan is missing one or more recorded cases")
    profiles = {"smooth":"平滑平衡","hill":"Hill 基准"}
    size = sum(a["raw_bytes"] for a in audit["runs"].values())
    total_steps = sum(int(t.duration_ns/t.dt_ns) for t in data if t.factor!="v3")
    report = ["# 第四轮三维算例目录","",
        "[V4 参数与改动](PARAMETERS.md) · [28 组参数表](parameters.csv) · [V3 两组参照](../v3/parameters.csv) · [运行说明](README.md) · [分因素比较](analysis/factor_effects.csv)","",
        f'收录已结束、完成三维数据检查且已复算方位分量的 {len(records)} 组第四版计算，共 {total_steps:,} 个主步，'
        f'保留 {size/1.e9:.2f} GB 本地数据。另列第三版两组参照。各组均为 0–1.60 µs，每 20 ns 一帧，含初始帧共 81 帧。',"",
        "单击算例名可查看该组参数，单击幅度可查看每帧的结果，单击版本号可查看当时使用的代码。"
        "格距用 mm，主步长和单个磁场子步的单位均为 ns。末帧幅度指相对初始场的第四方位分量，诊断平滑宽度 5 cm。","",
        "带 wide 的对照在原 64³ 网格外补充背景，保持 25 mm 格距，实际总网格为 80³。"
        "参数文件中 trial.method 和 loading.json 确定实际加载方式。继承的 case.loading 字段仅描述底层正反速度配对。",""]
    for key,label in profiles.items():
        report.extend(["## "+label,"",
            "| 算例 | 对照内容 | 网格 | 格距 | 每格宏粒子 | 主步 / 磁步 | 末帧幅度 | 线程 | 运行版本 |",
            "|---|---|---:|---:|---:|---:|---:|---:|---|"])
        for t in data:
            if t.profile!=key:
                continue
            row = table[t.name]
            d = directory(t)
            if t.factor=="v3":
                revision = sources[t.name]["solver_revision"]
            else:
                revision = audit["runs"][t.name]["revision"]
            link = f"https://github.com/dinhyi/Low-E-FRC-for-scientific-research/commit/{revision}"
            nthreads = read(d/"execution.json")["threads"]
            report.append(f'| [{t.name}]({links[t.name]}) | {description(t)} | {t.cells}³ | '
                f'{float(row["dx_mm"]):.2f} | {row["ppc"]} | {t.dt_ns:g} / {t.dt_ns/t.sub:g} | '
                f'[{float(row["B4_end_pct"]):.4f}%](analysis/{t.name}/history.csv) | {nthreads} | '
                f'[{revision[:7]}]({link}) |')
        report.append("")
    report.extend(["## 其他复核","",
        "- [十组 2 ns 起步试验](analysis/first_steps.csv)与[实际加载记录](analysis/first_steps.json)。",
        "- [附加加载与不同线程的短试验](analysis/loading_checks/)。",
        "- [实际磁场子步和空间离散项的推导](ORIGIN.md)。","",
        "短试验只保留校验结果，不计入本表的完整演化次数。各版本本机目录的 `runs/<算例名>/` 下保留 `parameters.json`、`inputs` 和 `execution.json`。"])
    return "\n".join(report)+"\n"


def make():
    audit = read(OUT/"audit.json")
    sources = read(ROOT/"v3"/"analysis"/"archive.json")
    for name, receipt in audit["runs"].items():
        if receipt["sha256_receipt"] != file_hash(HERE/"runs"/name/"complete.json"):
            raise ValueError(name)
    report = render_directory(audit, sources)
    (HERE/"RUNS.md").write_text(report, encoding="utf8", newline="\n")
    print("registered", len(audit["runs"]), "v4 +", len(sources), "v3")


if __name__=="__main__":
    make()
