"""Run both numerical implementations, optionally audit the published historical summary.
Python >=3.10 + NumPy >=1.24. Default is offline. Original files are not overwritten.
"""
import argparse
import csv
from hashlib import sha256
import json
from math import isclose
from pathlib import Path
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
PACK=ROOT.parent
TOL=3e-10

def commands(script,*args):
    subprocess.run([sys.executable,'-B','-X','utf8',str(ROOT/script),*map(str,args)],check=True)

def contents(p):
    if p.suffix=='.csv':
        with p.open('r',encoding='utf8',newline='') as f:
            return list(csv.DictReader(f))
    data=json.loads(p.read_text(encoding='utf8'))
    # Ignore only local runtime version strings in historical summaries.
    if 'meta' in data:
        for k in ('numpy','python'):
            data['meta'].pop(k,None)
    return data

def compare(a,b,where):
    if isinstance(a,dict):
        if not isinstance(b,dict) or set(a)!=set(b): raise AssertionError(where+' fields')
        return sum(compare(a[k],b[k],where+'/'+k) for k in a)
    if isinstance(a,list):
        if not isinstance(b,list) or len(a)!=len(b): raise AssertionError(where+' items')
        return sum(compare(x,y,where+'/'+str(i)) for i,(x,y) in enumerate(zip(a,b)))
    if a==b:return 1
    try:
        if isclose(float(a),float(b),rel_tol=TOL,abs_tol=TOL):return 1
    except (ValueError,TypeError):
        pass
    raise AssertionError((where,a,b))

def verify_files():
    manifest=PACK/'SHA256SUMS.txt'
    files=0
    for row in manifest.read_text(encoding='utf8').splitlines():
        digest,name=row.split('  ',1)
        p=(PACK/name).resolve()
        if not p.is_relative_to(PACK) or not p.is_file():
            raise AssertionError(name)
        if sha256(p.read_bytes()).hexdigest()!=digest:
            raise AssertionError(name+' differs from the delivered copy')
        files+=1
    print('Manifest verified:',files,'files.',flush=True)

def run(out,history,archive):
    if out.exists() and any(out.iterdir()):
        raise FileExistsError('Use a new or empty output directory: '+str(out))
    out.mkdir(parents=True,exist_ok=True)
    sim=out/'results'
    commands('replicate.py','--output',sim)
    commands('audit_model.py','--results',sim,'--out',out/'model_audit.json')
    commands('finite_cost.py','--results',sim,'--out',out)
    commands('finite_frontier.py','--output',out/'finite_frontier.json')
    items=[Path('results')/p.name for p in (ROOT/'results').glob('*') if p.suffix in ('.csv','.json')]
    items.extend(map(Path,['model_audit.json','finite_audit.json','finite_costs.csv','finite_frontier.json']))
    if history:
        source=['--archive',archive] if archive else []
        commands('holdout.py','--out',out/'holdout_results.json',*source)
        commands('check_history.py','--results',out/'holdout_results.json','--out',out/'history_audit.json',*source)
        items.extend([Path('holdout_results.json'),Path('history_audit.json')])
    results={}
    for file in sorted(items,key=str):
        ref=ROOT/file
        trial=out/file
        leaves=compare(contents(ref),contents(trial),file.as_posix())
        exact=sha256(ref.read_bytes()).digest()==sha256(trial.read_bytes()).digest()
        results[file.as_posix()]={'matching_fields':leaves,'byte_identical':exact}
    report=dict(status='pass',comparison_tolerance=TOL,history=history,results=results)
    (out/'comparison.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')
    print('Matched',sum(item['matching_fields'] for item in results.values()),'fields across',len(results),'files.')
    print('Report:',out/'comparison.json')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',default=Path('reproduced'),type=Path,help='New or empty output directory.')
    p.add_argument('--history',action='store_true',help='Include retrospective check. Uses the public archive unless --archive supplied.')
    p.add_argument('--archive',type=Path,help='Local unmodified December 2024 zip. Implies --history.')
    p.add_argument('--verify-only',action='store_true',help='Only check the package SHA-256 manifest.')
    a=p.parse_args()
    if a.verify_only:
        verify_files()
    else:
        run(a.out.resolve(),a.history or a.archive is not None,a.archive)

