from pathlib import Path
import os,sys,time
exp=Path(__file__).resolve().parents[1]
tool=exp.parents[2]/'simulation of FRC formation and transportation/formation_26.11_rebuild_v2'
sys.path[:0]=[str(tool),str(tool/'review/scnet_deploy_1208')]
import bridge as b
b.folder=exp/'private'
# Prefer an explicit deployment path. Keep machine-specific fallback outside Git.
b.t.REMOTE = (os.environ.get('FRC_REMOTE_ROOT') or
              (exp.parent/'15_v6_pec_e15_4us/private/remote_root.txt').read_text(encoding='utf-8').strip())
if not b.t.REMOTE.startswith('/') or b.t.REMOTE == '/':
    raise ValueError('Set FRC_REMOTE_ROOT to the absolute remote project directory')
rel='experiments/'+exp.name
def call(cmd,save=None):
    data=b.operation(str(time.time_ns()),'scnet-shell.exec-prepare',dict(clusterId=b.t.CLUSTER,cwd=b.t.REMOTE,command='e='+rel+'; '+cmd,timeoutSeconds=45),'execute')['details']
    out=data['stdout']
    print(out,data.get('stderr',''),flush=True)
    if save:(exp/'logs'/save).write_text(out,encoding='utf8')
    if data['exitCode']:raise RuntimeError(data['exitCode'])
    return out
def send(names):
    return b.transfer(str(time.time_ns())+'up','upload',dict(clusterId=b.t.CLUSTER,destinationPath=b.t.REMOTE+'/'+rel+'/scripts',localPaths=[str(exp/'scripts'/name) for name in names],overwrite=False))
def get(names):
    nm=str(time.time_ns())+'dl'
    b.get(nm,[rel+'/'+x for x in names])
    return b.folder/nm
