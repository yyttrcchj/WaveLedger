"""Compare the native midpoint type and curvature with a Gaussian density.

No electronic-structure code or molecular database is required. The input
model uses two electrons, two normalized unit-exponent s functions and the
normalized symmetric occupied orbital. Lengths are in bohr.
"""
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys

from generate import neutral_model
from multiwfn_agent.audit import pair_row
from multiwfn_agent.parsers import parse_aim


def analytic(r):
    s = math.exp(-r*r/2)
    rho = 4*(2/math.pi)**1.5*s/(1+s)
    axial = (2*r*r-4)*rho
    return rho, [-4*rho, -4*rho, axial]


def verify(directory, binary):
    directory.mkdir(parents=True)
    binary = Path(binary).resolve(strict=True)
    output = []
    for tag in ('12','13','16','20'):
        run = directory / tag
        run.mkdir()
        model = neutral_model(tag, run)
        (run/'settings.ini').write_bytes(b'  nthreads= 1\n  isilent= 1\n')
        # Inspect the unfiltered native survey before deciding whether the
        # native path menu is applicable. The analytic type plays no part here.
        def collect(menu, transcript):
            with (run/transcript).open('wb') as log:
                subprocess.run([str(binary), model.name], cwd=run, input=menu,
                               stdout=log, stderr=subprocess.STDOUT, timeout=90, check=True)
        collect(b'2\n-11\n1\n3\n2\n7\n-1\n-10\nq\n','survey.txt')
        survey=(run/'CPprop.txt').read_bytes()
        (run/'survey-CPprop.txt').write_bytes(survey)
        has_bcp=bool(re.search(rb'CP\s+\d+,\s*Type\s+\(3,-1\)',survey))
        transcript='survey.txt'
        if has_bcp:
            transcript='paths.txt'
            collect(b'2\n-11\n1\n3\n2\n8\n7\n-1\n-4\n4\n0\n-10\nq\n',transcript)
        text=(run/'CPprop.txt').read_text(errors='replace')
        blocks=re.split(r'(?m)^\s*-+\s+CP\s+(\d+),\s*Type\s+(\(3,[+-]?\d+\))\s*-+\s*$',text)
        midpoint=[]
        for idx, kind, body in zip(blocks[1::3],blocks[2::3],blocks[3::3]):
            def fields(label):
                m=re.search(r'(?m)^\s*'+re.escape(label)+r':[ \t]*(.+)$',body)
                return list(map(float,m[1].split()))
            if math.dist(fields('Position (Bohr)'),[0.,0.,0.])<1e-4:
                midpoint.append((idx,kind,fields('Density of all electrons')[0],fields('Eigenvalues of Hessian')))
        if len(midpoint)!=1:
            raise ValueError(f'{tag}: expected one midpoint, found {len(midpoint)}')
        idx,kind,rho,hessian=midpoint[0]; r=int(tag)/10; expected,curv=analytic(r)
        target='(3,-1)' if curv[-1]>0 else '(3,-3)'
        if (kind!=target or abs(rho-expected)>1e-7 or len(hessian)!=3
                or any(not math.isfinite(v) or abs(v-w)>1e-6 for v,w in zip(hessian,curv))
                or not math.isfinite(rho)):
            raise ValueError(f'{tag}: unexpected type, density or Hessian')
        parsed=parse_aim((run/transcript).read_text(errors='replace'),str(run))
        pair=pair_row(parsed['summary'],[1,2])
        if pair['status'] != ('matched' if target=='(3,-1)' else 'absent'):
            raise ValueError(f'{tag}: unexpected atom-pair assignment {pair}')
        output.append(dict(R_bohr=r,type=kind,native_index=int(idx),rho=rho,pair_status=pair['status'],
                           hessian=hessian,analytic_rho=expected,analytic_hessian=curv,
                           input_sha256=hashlib.sha256(model.read_bytes()).hexdigest()))
    version=re.search(r'\bVersion\s+(\d{4}\.\d+\.\d+)',(run/transcript).read_text(errors='replace'))[1]
    report=dict(version=version,binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),rows=output)
    if version != '2026.12.11':raise ValueError('This control requires Multiwfn 2026.12.11')
    (directory/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    return report


if __name__=='__main__':
    print(json.dumps(verify(Path(sys.argv[1]).resolve(),os.environ['MULTIWFN_BINARY']),indent=2))
