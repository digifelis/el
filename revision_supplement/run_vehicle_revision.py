"""Run the static or RC experiment on a fresh disposable copy of the licensed vehicle."""
import argparse
from pathlib import Path
import os
import shutil
import subprocess
from tempfile import mkdtemp

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--package',required=True,type=Path,help='Extracted v03 reproduction package')
parser.add_argument('--model-root',required=True,type=Path,help='Root containing VirtualVehicle/')
parser.add_argument('--matlab',default='matlab')
parser.add_argument('--rc',action='store_true')
args=parser.parse_args()
here=Path(__file__).resolve().parent
work=Path(mkdtemp(prefix='evrev_'))
project=args.model_root.resolve()/'VirtualVehicle'
assert (project/'VirtualVehicle/VirtualVehicle.prj').exists()
shutil.copytree(project,work/'VirtualVehicle',ignore=shutil.ignore_patterns('slprj','*.slxc','b'))
code=work/'research/kod/powertrain'
source=args.package.resolve()/'yeni_calisma'
shutil.copytree(source/'kod/powertrain',code)
shutil.copytree(source/'veri',work/'research/veri')
name='pt_rc_revision' if args.rc else 'pt_revision'
result=work/'results'
result.mkdir()
shutil.copy2(here/(name+'.m'),result)
if args.rc:
    shutil.copy2(here/'insert_rc.m',result)
    f=code/'pt_run.m'
    s=f.read_text(encoding='utf8')
    token="    load_system('ConfiguredEv1EmVirtualVehicle');"
    assert s.count(token)==1
    s=s.replace(token,"    load_system('BatteryMapped'); insert_rc('BatteryMapped/Lithium Ion Battery Pack'); save_system('BatteryMapped'); bdclose('BatteryMapped');\n"+token)
    f.write_text(s,encoding='utf8')
def matpath(path):return path.as_posix().replace("'","''")
env=dict(os.environ,EVBMS_PT_MODEL_ROOT=str(work))
env.pop('PT_NOINSERT',None)
if os.name=='nt':env['CL']=(env.get('CL','')+' /D_UCRT_NOISY_NAN').strip()
print('Results directory:',result,flush=True)
subprocess.run([args.matlab,'-batch',"addpath('%s'); addpath('%s'); %s"%(matpath(code),matpath(result),name),'-logfile',str(result/'run.log')],cwd=work,env=env,check=True)
