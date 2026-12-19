"""Synthetic four-centre control for a wrong-sign change at a fixed native ordinal.

Two normalized symmetric orbitals on two widely separated pairs of unit s
Gaussians are orthonormalized in their overlap metric and doubly occupied.
The atom order is fixed across both structures.
"""
from pathlib import Path
import hashlib, json, math, os, re, subprocess, sys

def model(path, lengths, order, rotate=False):
    xyz=[((-x if rotate else x),0.,s*r/2) for x,r in zip((-6.,6.),lengths) for s in (-1,1)]
    overlap=[[math.exp(-math.dist(a,b)**2/2) for b in xyz] for a in xyz]
    def inner(a,b):return sum(a[i]*b[j]*overlap[i][j] for i in range(4) for j in range(4))
    def norm(a):return [x/math.sqrt(inner(a,a)) for x in a]
    u=norm([1,1,0,0]); v=[0,0,1,1]; uv=inner(u,v); v=norm([b-uv*a for a,b in zip(u,v)])
    assert abs(inner(u,v))<1e-12
    text=['[Molden Format]','[Title]','Analytic four-centre correspondence control','[Atoms] AU']
    for i,j in enumerate(order,1):text.append('H %d 1 %.12f %.12f %.12f'%(i,*xyz[j-1]))
    text+=['[GTO]'];
    for i in range(1,5):text += [f'{i} 0',' s 1 1.0',' 1.0 1.0','']
    text+=['[MO]']
    for vec in (u,v):text+=[' Sym= A',' Ene= -0.5',' Spin= Alpha',' Occup= 2.0']+[f' {i} {vec[j-1]:.18e}' for i,j in enumerate(order,1)]
    path.write_text('\n'.join(text)+'\n',newline='\n')
    return 4*(2/math.pi)**1.5*math.exp(-lengths[1]**2/2)/(1+math.exp(-lengths[1]**2/2))

def verify(directory,binary):
    directory.mkdir(parents=True); binary=Path(binary).resolve(strict=True); rows=[]
    for label,lengths,order in [('A',(2.35,1.8),[1,2,3,4]),('B0',(1.6,2.0),[1,2,3,4]),('B',(1.6,2.0),[1,2,3,4])]:
        d=directory/label;d.mkdir();p=d/'model.molden';expected=model(p,lengths,order,rotate=(label=='B'))
        (d/'settings.ini').write_bytes(b'  nthreads= 1\n  isilent= 1\n')
        with (d/'stdout.txt').open('wb') as f:
            subprocess.run([str(binary),p.name],input=b'2\n-11\n1\n3\n2\n8\n7\n-1\n-4\n4\n0\n-10\nq\n',cwd=d,stdout=f,stderr=subprocess.STDOUT,check=True,timeout=120)
        text=(d/'CPprop.txt').read_text(errors='replace'); out={}
        parts=re.split(r'(?m)^\s*-+\s+CP\s+(\d+),\s*Type\s+(\(3,[+-]?\d+\))\s*-+\s*$',text)
        for idx,t,body in zip(parts[1::3],parts[2::3],parts[3::3]):
            if t!='(3,-1)':continue
            endpoints=re.search(r'Connected atoms:([^\r\n]+)',body)
            if not endpoints:continue
            ids=[int(n) for n in re.findall(r'(\d+)\s*\(',endpoints[1])]
            if len(ids)==2:out[int(idx)]=dict(labels=sorted(order[n-1] for n in ids),rho=float(re.search(r'Density of all electrons:\s*(\S+)',body)[1]))
        hit=[i for i,x in out.items() if x['labels']==[3,4]]
        if len(hit)!=1 or abs(out[hit[0]]['rho']-expected)>1e-7:raise ValueError(f'{label}: raw assignments {out}')
        from multiwfn_agent.parsers import parse_aim
        from multiwfn_agent.audit import pair_row
        result=pair_row(parse_aim((d/'stdout.txt').read_text(errors='replace'),str(d))['summary'],[order.index(k)+1 for k in (3,4)])
        if result['status']!='matched' or result['cp_index']!=hit[0] or result['values']['rho']!=out[hit[0]]['rho']:raise ValueError(f'pair assignment disagreement: {result}')
        if not rows:index=hit[0]
        rows.append(dict(geometry=label,canonical_order_in_file=order,tracked_index=hit[0],rho=out[hit[0]]['rho'],fixed_index=index,fixed_result=out[index],analytic_isolated_pair_rho=expected,sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
    if abs(rows[1]['rho']-rows[2]['rho'])>1e-7:raise ValueError('rotation changed pair density')
    fixed=rows[-1]['fixed_result']['rho']/rows[0]['fixed_result']['rho']; tracked=rows[-1]['rho']/rows[0]['rho']
    if not fixed>1>tracked:raise ValueError(f'fixed and tracked ratios: {fixed} and {tracked}')
    report=dict(version=re.search(r'\bVersion\s+(\d{4}\.\d+\.\d+)',(d/'stdout.txt').read_text(errors='replace'))[1],binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),rows=rows,fixed_ratio=fixed,tracked_ratio=tracked)
    if report['version'] != '2026.12.11':raise ValueError('This control requires Multiwfn 2026.12.11')
    (directory/'report.json').write_text(json.dumps(report,indent=2)+'\n');return report

if __name__=='__main__':print(json.dumps(verify(Path(sys.argv[1]).resolve(),os.environ['MULTIWFN_BINARY']),indent=2))
