"""Run the eleven reconstruction controls from the designated Core checkout."""
from pathlib import Path
import argparse, json, os, subprocess, sys

study=Path(__file__).resolve().parent
core=study.parents[4]

def main(out):
    out=out.resolve()
    if out.exists() or out.is_relative_to(core):
        raise SystemExit('Choose a fresh run directory outside the checkout')
    out.mkdir(parents=True)
    lib=out/'library'
    lib.mkdir()
    env=dict(os.environ,R_LIBS_USER=str(lib),OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
    subprocess.run(['R','CMD','INSTALL','--library='+str(lib),str(core)],check=True,env=env)
    for condition in json.loads((study/'inputs/cases.json').read_text()):
        case_id=condition['case_id']
        ret=subprocess.run(['Rscript','--vanilla',str(study/'scripts/case.R'),str(study),str(out),case_id],env=env)
        expected=1 if case_id=='S03' else 0
        if ret.returncode!=expected:
            raise SystemExit(f'{case_id}: expected exit {expected}, got {ret.returncode}')
    subprocess.run(['Rscript','--vanilla',str(study/'scripts/reader.R'),str(study),str(out)],check=True,env=env)
    subprocess.run([sys.executable,'-I',str(study/'scripts/check_saved.py'),'--root',str(study),'--out',str(out)],check=True,env=env)

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--out',required=True,type=Path)
if __name__=='__main__':
    main(parser.parse_args().out)
