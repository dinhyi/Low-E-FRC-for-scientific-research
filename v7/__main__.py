"""Serial V7 benchmark. Run under Python 3.11 with -B and assertions enabled."""
import argparse
import json
import os
import sys


def _tokens(values, allowed, parser):
    if values is None:
        return None
    items = [s.strip() for field in values for s in field.split(',')]
    if len(items) != len(set(items)) or not set(items) <= set(allowed):
        parser.error(f'expected unique values from {allowed}')
    return items


def main():
    if not __debug__:
        raise RuntimeError('Do not use -O: the archived solvers rely on assertions')
    sys.dont_write_bytecode = True
    for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
        os.environ[var] = '1'
    from . import cases, storage as st
    parser = argparse.ArgumentParser(prog='python -B -m v7', description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    for command, help_text in (
        ('legacy','check six frozen Hill references'),
        ('equilibrium','solve and screen the 2-D GS matrix'),
        ('linear','solve the n=1..4 principal spectrum and focus refinements'),
        ('compare','pair at equal wall and select qualified candidates'),
        ('plot','render the comparison in four PNG figures'),
        ('audit','validate the complete run and write manifest.json')):
        sub = commands.add_parser(command, help=help_text)
        sub.add_argument('--experiment', type=int, default=23, choices=[23])
        if command in ('equilibrium','linear'):
            sub.add_argument('--cases', nargs='+', metavar='CASE', help='space or comma separated')
        if command == 'equilibrium':
            sub.add_argument('--only-coarse', action='store_true', help='write only to results/coarse/')
        if command == 'linear':
            sub.add_argument('--n-fem', type=int, choices=range(10,65), metavar='10..64')
            sub.add_argument('--closures', nargs='+', metavar='std|eff')
    args = parser.parse_args()
    cfg, criteria = cases.load(args.experiment)
    limits = criteria['storage']
    names = _tokens(getattr(args,'cases',None), cases.NAMES, parser)
    closures = _tokens(getattr(args,'closures',None), ('std','eff'), parser)
    rss = limits['linear_rss_mib' if args.command=='linear' else 'gs_rss_mib']
    st.budget(st.footprint(),0,limits['experiment_bytes'])
    snap = st.history()
    stamp = st.RESULTS/'history.json'
    if stamp.exists() and json.loads(stamp.read_text(encoding='utf-8')) != snap:
        raise RuntimeError('historical file metadata changed since first V7 invocation')
    if not stamp.exists():
        st.save_json(stamp,snap)
    if snap['unreadable']:
        print('Unscanned history paths:', *snap['unreadable'], file=sys.stderr)
    try:
        from . import workflow, report
        if args.command == 'legacy':
            workflow.replay()
        elif args.command == 'equilibrium':
            workflow.equilibrium(cfg,criteria,names,args.only_coarse)
        elif args.command == 'linear':
            workflow.linear(cfg,criteria,names,args.n_fem,closures)
        elif args.command == 'compare':
            report.compare(cfg,criteria)
        elif args.command == 'plot':
            from .plot import render
            render(cfg,criteria)
        else:
            report.audit(cfg,criteria,snap)
    finally:
        if st.history() != snap:
            raise RuntimeError('historical file metadata changed during run')
        size = st.footprint()
        st.budget(size,0,limits['experiment_bytes'])
        print(f'Exp 23: {size:,} bytes, peak RSS {st.check_rss(rss)/2**20:.1f} MiB')


if __name__ == '__main__':
    main()
