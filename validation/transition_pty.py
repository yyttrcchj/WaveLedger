"""Check export-scoped absence and midpoint curvature through the installed CLI."""
import json, math, re, subprocess, sys
from pathlib import Path
from generate import neutral_model
from topology_transition import analytic
from multiwfn_agent.audit import read, pair_row


def run(directory):
    directory=directory.resolve();directory.mkdir(parents=True,exist_ok=False);rows=[]
    for tag in ('12','13','16','20'):
        m=neutral_model(tag,directory); t=subprocess.run(['waveledger','run',str(m),'--analysis','aim',
            '--threads','1','--output-dir',str(directory/'work'),'--timeout','20','--json'],capture_output=True,text=True,timeout=35)
        (directory/(tag+'-cli.json')).write_text(t.stdout);task=json.loads(t.stdout)
        if t.returncode or task['status']!='success':raise ValueError(f'{tag}: {task.get("warnings")} {t.stderr[-250:]}')
        manifest=read(task['manifest_path']);summary=manifest['result']['summary'];pair=pair_row(summary,[1,2]);r=int(tag)/10
        pts=[q for q in summary['critical_points'] if math.dist(q['coordinates_bohr'],[0,0,0])<1e-4]
        expected,e=analytic(r);kind='(3,-1)' if e[-1]>0 else '(3,-3)';status='matched' if kind=='(3,-1)' else 'absent'
        if len(pts)!=1 or pair['status']!=status:raise ValueError(f'{tag}: {pts}, {pair}')
        p=pts[0];h=p['hessian_eigenvalues_au'];raw=Path(task['stdout_path']).read_text(errors='replace')
        path=bool(re.search(r'Totally found\s+\d+ new paths',raw))
        if (p['type']!=kind or path!=(status=='matched') or abs(p['rho']-expected)>1e-7 or
                len(h)!=3 or max(abs(x-y) for x,y in zip(sorted(h),e))>1e-6):raise ValueError(str(p))
        rows.append(dict(R_bohr=r,type=kind,pair_status=pair['status'],index=p['index'],rho=p['rho'],
                     eigenvalues=h,requested_paths=path,exit_code=task['exit_code']))
    result=dict(version=manifest['software']['multiwfn_version'],binary_sha256=manifest['software']['binary_sha256'],rows=rows)
    (directory/'summary.json').write_text(json.dumps(result,indent=2)+'\n');return result


if __name__=='__main__':print(json.dumps(run(Path(sys.argv[1])),indent=2))
