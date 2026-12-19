"""Compare two same-named public wavefunctions in both request orders.

Optional dependency: pyMultiwfn 2.1.0 at the revision in the validation guide.
The direct stdin reference reads the final native ADCH table independently.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess

from pymultiwfn import Menu, Multiwfn, MultiwfnAnalysis

DIGEST = 'd2647db4cc1339f622dde11e2c72428f81a1a41101eb48b794cf15777db9ea28'


def compare(inputs, dest):
    exe = Path(os.environ['MULTIWFN_BINARY']).resolve()
    if hashlib.sha256(exe.read_bytes()).hexdigest() != DIGEST:
        raise ValueError('Use the published Multiwfn 2026.12.11 Linux noGUI executable.')
    dest = dest.resolve(); dest.mkdir(parents=True, exist_ok=False)
    cases = ['cc-pvdz-27', 'cc-pvdz-35']; ref = {}; rows = []
    for key in cases:
        model = inputs/key/'water.molden'; d=dest/('native-'+key); d.mkdir()
        (d/'settings.ini').write_text('  nthreads= 1\n')
        s=subprocess.run([exe,model],cwd=d,input='7\n11\n1\nn\n0\nq\n',text=True,capture_output=True,check=True,timeout=60).stdout
        (d/'stdout.txt').write_text(s)
        final=s.split('Final atomic charges:')
        if len(final)!=2: raise ValueError('expected a unique final ADCH table')
        atoms=re.findall(r'^\s*Atom\s*(\d+)\s*\(\s*([A-Za-z]+)\s*\)\s*:\s*([-+.\dEe]+)',final[1],re.M)[:6]
        ref[key]=[float(x[2]) for x in atoms]
        if ([int(x[0]) for x in atoms]!=list(range(1,7)) or [x[1] for x in atoms]!=['O','H','H','O','H','H'] or abs(sum(ref[key]))>1e-6): raise ValueError('incomplete native reference')
    if max(abs(x-y) for x,y in zip(*ref.values()))<1e-5: raise ValueError('reference vectors should differ')
    for i,seq in enumerate((cases,cases[::-1])):
        for stage,key in enumerate(seq):
            model=inputs/key/'water.molden'
            for mode in ('shared','nocache','isolated','waveledger'):
                d=dest/str(i)/mode/(key if mode=='isolated' else 'both');d.mkdir(parents=True,exist_ok=True)
                if mode=='waveledger':
                    cmd=['waveledger','run',str(model),'--analysis','adch','--threads','1','--params','{"claim_use":"quantitative"}','--upstream-log',str(model.parent/'producer.json'),'--conversion',str(model.parent/'conversion.sha256'),'--output-dir',str(d),'--json']
                    r=json.loads(subprocess.check_output(cmd,text=True,timeout=90));m=json.loads(Path(r['manifest_path']).read_text())
                    q=[x['charge'] for x in r['summary']['atoms']]; recorded=m['input']['path']; jobs=int(r['status']=='success')
                else:
                    folder=d/'water.molden.output';folder.mkdir(exist_ok=True);(folder/'settings.ini').write_text('  nthreads= 1\n')
                    a=MultiwfnAnalysis(model,analyses=[Menu.ADCH_CHARGE],cached=mode!='nocache')
                    a.run(multiwfn=Multiwfn(exe),timeout=60,work_dir=d)
                    j=json.loads((folder/'water.json').read_text()); last=[x for x in j['analyses']['ADCH_CHARGE']['parsed']['results'] if x['stage']=='final']
                    if len(last)!=1: raise ValueError('incomplete pyMultiwfn result')
                    q=[x['charge'] for x in last[0]['charges']]; recorded=j['input_file']; jobs=len(a.jobs)
                if len(q)!=6 or not all(map(math.isfinite,q)): raise ValueError('incomplete charge vector')
                rows.append(dict(order=i,stage=stage,case=key,mode=mode,jobs=jobs,current=Path(recorded).resolve()==model,correct=q==ref[key],max_abs_error_e=max(abs(x-y) for x,y in zip(q,ref[key]))))
    (dest/'report.json').write_text(json.dumps(dict(native='2026.12.11',binary_sha256=DIGEST,reference=ref,rows=rows),indent=2)+'\n')
    return rows


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('new_output',type=Path);a=p.parse_args()
    for row in compare(Path(__file__).resolve().parent/'water',a.new_output):print(row)
