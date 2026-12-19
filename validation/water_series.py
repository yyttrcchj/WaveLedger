"""Run the predesigned water dimer distance and atom-permutation controls on Linux."""
import argparse
import copy
import json
import math
import os
from pathlib import Path
import subprocess

from multiwfn_agent.provenance import sha256_file
from multiwfn_agent.series import from_files


def write(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n', encoding='utf8')


def design(inputs):
    methods = ['aim', 'adch', 'cm5', 'hirshfeld']
    plan = dict(elements=['O', 'H', 'H', 'O', 'H', 'H'], distance=[1, 4], tolerance=1.e-5,
                methods=methods, pairs=[[2, 4]], fragment=[4, 5, 6], parameters={'claim_use':'quantitative'},
                threads=1, binary_sha256=sha256_file(os.environ['MULTIWFN_BINARY']),
                settings_sha256='66f7870716889bc17ca032ef8f3245deddd5e49d08a356d352211cff3f6ff8b9', rows=[])
    cases=[(basis, d, False) for basis in ('cc-pvdz', 'aug-cc-pvdz') for d in (27,29,32,35)]
    cases.append(('aug-cc-pvdz', 32, True))
    for basis, d, perm in cases:
        key = f'{basis}-{d}'+('-permuted' if perm else '')
        folder = inputs/key
        local_order = [4,6,5,1,3,2] if perm else [1,2,3,4,5,6]
        plan['rows'].append(dict(id=key, target=d/10, indices=[local_order.index(i)+1 for i in range(1,7)],
                                 upstream_model=dict(format='pyscf', method='RHF', basis=basis),
                                 input_sha256=sha256_file(folder/'water.molden'),
                                 evidence={name:sha256_file(folder/f) for name,f in [('upstream_log','producer.json'),('conversion','conversion.sha256')]}))
    return plan


def run(inputs, output):
    inputs, output = inputs.resolve(), output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    plan = design(inputs); path=output/'plan.json'; write(path,plan); frozen=sha256_file(path)
    records=[]
    for row in plan['rows']:
        work=inputs/row['id']; manifests=[]
        for name in plan['methods']:
            cmd=['waveledger','run',str(work/'water.molden'),'--analysis',name,'--threads','1','--params',json.dumps(plan['parameters']),
                 '--upstream-log',str(work/'producer.json'),'--conversion',str(work/'conversion.sha256'),
                 '--timeout','60','--output-dir',str(output/'runs'),'--json']
            proc=subprocess.run(cmd,text=True,capture_output=True,timeout=90)
            task=json.loads(proc.stdout)
            if proc.returncode or task['status']!='success':
                raise ValueError(f"{row['id']}/{name}: {task.get('errors')}, {task.get('warnings')}, {task.get('error')}")
            manifests.append(str(Path(task['manifest_path']).relative_to(output)))
        records.append(dict(id=row['id'], manifests=manifests))
    record_file=output/'records.json'; write(record_file,dict(plan_sha256=frozen, records=records))
    result=from_files(path,record_file);write(output/'result.json',result)
    if not result['ok']:
        raise ValueError(str([r for r in result['rows'] if r['status']!='matched']))
    # The independent AO calculation is consulted only after all native decisions.
    ref=json.loads((inputs/'reference.json').read_text()); byid={r['id']:r for r in ref['rows']}
    for row in result['rows']:
        p=row['pairs'][0]; other=byid[row['id']]
        if (p['pair']!=other['target_local_pair'] or p['labels']!=[2,4] or
                abs(p['values']['rho']-other['reference']['rho'])>1.e-7):
            raise ValueError('wrong atom pair or density: '+row['id'])
    before, after=result['rows'][6],result['rows'][8]
    diffs={k:abs(x-after['fragment']['charge_e'][k]) for k,x in before['fragment']['charge_e'].items()}
    if max(diffs.values())>2.e-7: raise ValueError(f'permuted fragment charges: {diffs}')
    # Negative tests change one aspect at a time. All deviations are labelled in the output.
    controls={}
    def trial(name, spec, rec, expected):
        pp, rr = output/(name+'-plan.json'), output/(name+'-records.json')
        write(pp,spec); write(rr,dict(plan_sha256=sha256_file(pp),records=rec)); verdict=from_files(pp,rr)
        if verdict['ok']!=expected or (expected and verdict['rows']!=result['rows']): raise ValueError(name)
        controls[name]=dict(ok=verdict['ok'], issues=[dict(id=r['id'],status=r['status'],reason=r.get('reason'),
                         pair_status=[p['status'] for p in r.get('pairs',[])]) for r in verdict['rows'] if r['status']!='matched'])
    trial('reverse',plan,records[::-1],True)
    s=copy.deepcopy(records);s[0]['manifests'],s[4]['manifests']=s[4]['manifests'],s[0]['manifests'];trial('swap_basis_rows',plan,s,False)
    trial('duplicate',plan,records+records[:1],False);trial('omission',plan,records[1:],False)
    p=copy.deepcopy(plan);p['rows'][-1]['indices']=list(range(1,7));trial('identity_for_permutation',p,records,False)
    p=copy.deepcopy(plan);p['rows'][0]['upstream_model']['basis']='aug-cc-pvdz';trial('wrong_declared_basis',p,records,False)
    p=copy.deepcopy(plan);p['rows'][0]['target']+=0.01;trial('wrong_distance',p,records,False)
    binary_ids={(m['software']['multiwfn_version'],m['software']['binary_sha256'])
                for rec in records for f in rec['manifests'] for m in [json.loads((output/f).read_text())]}
    if binary_ids!={('2026.12.11',plan['binary_sha256'])}:raise ValueError('unexpected native build in manifests')
    report=dict(version=next(iter(binary_ids))[0], binary_sha256=plan['binary_sha256'], methods=plan['methods'],
                plan_sha256=frozen, rows=result['rows'], permuted_charge_abs_error_e=diffs, controls=controls)
    write(output/'summary.json',report);return report


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__); parser.add_argument('inputs',type=Path);parser.add_argument('new_directory',type=Path)
    a=parser.parse_args();out=run(a.inputs,a.new_directory);print(f"{len(out['rows'])} accepted rows, {len(out['controls'])} control scenarios")
