"""Run inside the project root with calculations/ linked to the archived input set."""
from pathlib import Path
import sys,subprocess,json,os
root=Path.cwd()
out=root/sys.argv[1]
out.mkdir()
def call(target,*args):
    p=subprocess.run([sys.executable,"-B","-m",*map(str,args)],text=True,capture_output=True,timeout=180)
    (out/(target+'.json')).write_text(p.stdout)
    if p.returncode:
        print(target,'FAILED',p.stderr[-250:],p.stdout[:250],flush=True)
        return {}
    return json.loads(p.stdout)

report={}
paths={}
for label,folder in [('linear','acetone-br2/orca'),('bent','acetone-br2/orca-min'),('iodine','acetone-i2/orca-min')]:
    base=root/'calculations'/folder
    for method in ['hirshfeld','cm5','adch','aim','esp']:
        name=label+'_'+method
        r=call(name,'multiwfn_agent','run',base/'orca.molden','--analysis',method,'--params','{"claim_use":"quantitative"}','--threads',1,'--timeout',90,'--upstream-log',base/'orca.out','--conversion',base/'conversion.sha256','--output-dir',out/'runs','--json')
        if not r:continue
        m=r['manifest_path']
        paths[name]=m
        a=call(name+'_audit','multiwfn_agent.audit','replay',m,'--output-dir',out/'replayed')
        d={'status':r['status'],'replay':a.get('ok',False),'fields':len(a.get('checks',[])),'max_error':max((x['delta'] for x in a.get('checks',[])),default=None)}
        if method=='aim':
            d['contact']=call(name+'_contact','multiwfn_agent.audit','track',3,11,m).get('points',[{}])[0]
        elif method!='esp':
            d['charges']=[x['charge'] for x in r['summary']['atoms']]
        report[name]=d
        print(name,d['replay'],d['fields'],flush=True)
        (out/'summary.json').write_text(json.dumps(report,indent=2))
if len(report)!=15 or not all(d['replay'] for d in report.values()):sys.exit(1)
if not call('track_br','multiwfn_agent.audit','track',3,11,paths['linear_aim'],paths['bent_aim']):
    sys.exit(1)
for label in ('linear','bent','iodine'):
    manifests=[paths[label+'_'+method] for method in ('hirshfeld','cm5','adch')]
    if not call(label+'_panel','multiwfn_agent.audit','charges',*manifests,'--atoms',11,12):
        sys.exit(1)
