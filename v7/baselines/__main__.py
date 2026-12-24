"""CLI summary for official V7 Smooth-SOL PEC baselines."""
from . import get_metadata, list_baselines, table_path


def main():
    header = f"{'Baseline':<8} {'Legacy':<6} {'Rw(m)':>7} {'Phi(mWb)':>9} {'Loader':<6} {'4us Retain':>11} {'B4(25mm)':>9} {'SHA-256':<12}"
    print(header)
    print('-' * len(header))
    for name in list_baselines():
        m = get_metadata(name)
        table_path(name, verify=True)
        p = m['parameters']
        eq = m['equilibrium_2d']
        w = m['warpx_3d_4us']
        print(
            f"{name:<8} {m['legacy_code']:<6} {p['rw_m']:>7.3f} {eq['phi_mwb']:>9.2f} "
            f"{w['loader']:<6} {w['retain_pct']:>10.3f}% {w['B_n4_25_pct']:>8.2f}% {m['sha256'][:12]}"
        )


if __name__ == '__main__':
    main()
