"""Run the installed Linux WaveLedger CLI against the open water AO reference."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

from multiwfn_agent.audit import pair_row, read


def run(reference_dir, output):
    reference_dir=reference_dir.resolve(); output=output.resolve(); output.mkdir(parents=True,exist_ok=False)
    ref=json.loads((reference_dir/'reference.json').read_text()); rows=[]
    limits=dict(position_bohr=1e-4, rho=1e-7, laplacian=1e-6, eigenvalue=1e-6)
    for r in ref['rows']:
        model=reference_dir/r['id']/'water.molden'; digest=hashlib.sha256(model.read_bytes()).hexdigest()
        if digest!=r['molden_sha256']:
            raise ValueError('Reference belongs to a different wavefunction: '+r['id'])
        c=subprocess.run(['waveledger','run',str(model),'--analysis','aim','--threads','1','--timeout','45',
                          '--output-dir',str(output/'work'),'--json'],stdout=subprocess.PIPE,text=True,timeout=75)
        (output/(r['id']+'-cli.json')).write_text(c.stdout)
        task=json.loads(c.stdout)
        if c.returncode or task['status']!='success':
            raise ValueError(f"{r['id']}: {task.get('warnings')} {task.get('error')}")
        m=read(task['manifest_path']); s=m['result']['summary']; p=pair_row(s,r['target_local_pair']); a=r['reference']
        if p['status']!='matched' or p['pair']!=a['endpoints'] or not p['hessian_au']:
            raise ValueError('Unresolved native endpoint/curvature: '+str(p))
        er=dict(position_bohr=math.dist(p['xyz_bohr'],a['xyz_bohr']),rho=abs(p['values']['rho']-a['rho']),
                laplacian=abs(p['values']['laplacian']-a['laplacian']),
                eigenvalue=max(abs(x-y) for x,y in zip(sorted(p['hessian_au']),a['eigenvalues'])))
        if not all(math.isfinite(v) and v<=limits[k] for k,v in er.items()):
            raise ValueError(f"{r['id']} independent AO differences {er}")
        fixed=pair_row(s,[2,4]); rows.append(dict(id=r['id'], input_sha256=digest, cp_index=p['cp_index'],
              target_pair=p['pair'], native_rho=p['values']['rho'],native_laplacian=p['values']['laplacian'],
              native_eigenvalues=p['hessian_au'],native_xyz_bohr=p['xyz_bohr'],absolute_errors=er,
              unremapped_pair_2_4=fixed['status']))
    if len(rows)!=9 or rows[-1]['unremapped_pair_2_4']=='matched':
        raise ValueError('The nonidentity-index control did not distinguish the intended pair')
    result=dict(binary_sha256=hashlib.sha256(Path(os.environ['MULTIWFN_BINARY']).read_bytes()).hexdigest(),
                version=m['software']['multiwfn_version'],execution='Linux PTY',limits=limits,rows=rows,
                maximum_errors={k:max(q['absolute_errors'][k] for q in rows) for k in limits})
    (output/'summary.json').write_text(json.dumps(result,indent=2)+'\n');return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('reference',type=Path);parser.add_argument('new_directory',type=Path)
    args=parser.parse_args();print(json.dumps(run(args.reference,args.new_directory),indent=2))
