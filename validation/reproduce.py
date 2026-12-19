"""Run the public CPiP examples from an installed Linux WaveLedger package."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time
from importlib.metadata import version

HERE = Path(__file__).resolve().parent
RELEASE = '2026.12.11'
EXECUTABLE_SHA256 = 'd2647db4cc1339f622dde11e2c72428f81a1a41101eb48b794cf15777db9ea28'


def run(dest):
    if sys.platform != 'linux':
        raise SystemExit('Use Linux with a pseudo-terminal.')
    digest = hashlib.sha256(Path(os.environ['MULTIWFN_BINARY']).read_bytes()).hexdigest()
    if digest != EXECUTABLE_SHA256:
        raise SystemExit(f'For the published benchmark use the {RELEASE} Linux noGUI executable with SHA-256 {EXECUTABLE_SHA256}.')
    dest=dest.resolve(); dest.mkdir(parents=True,exist_ok=False)
    jobs=[('gaussian','check.py',[], 'summary.json'), ('h3-stdin','native_series.py',[],None),
          ('ordinal','ordinal_control.py',[],'report.json'), ('curvature-stdin','topology_transition.py',[],'report.json'),
          ('curvature-pty','transition_pty.py',[],'summary.json'), ('water-field','water_native.py',[HERE/'water'],'summary.json'),
          ('water-series','water_series.py',[HERE/'water'],'summary.json')]
    result=dict(waveledger=version('waveledger'),python=platform.python_version(),multiwfn=RELEASE,
                binary_sha256=digest,threads=1,platform=platform.system()+' '+platform.machine(), tests=[])
    for name,script,args,report in jobs:
        start=time.monotonic(); d=dest/name; log=dest/(name+'.log'); print('Running', name, flush=True)
        with log.open('wb') as f:
            p=subprocess.run([sys.executable,HERE/script,*args,d], stdout=f, stderr=subprocess.STDOUT,
                             env={**os.environ,'OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1'})
        if not p.returncode and report is None:
            data=json.loads(log.read_text()); (d/'summary.json').write_text(json.dumps(data,indent=2)+'\n'); report='summary.json'
        if p.returncode:
            raise SystemExit(f'{name} exited {p.returncode}. See {log}.')
        data=json.loads((d/report).read_text())
        if 'version' in data and data['version'] != RELEASE: raise ValueError(name+' version')
        if 'binary_sha256' in data and data['binary_sha256'] != digest: raise ValueError(name+' digest')
        result['tests'].append(dict(name=name,report=f'{name}/{report}',elapsed_s=round(time.monotonic()-start,3),
                                    bytes=sum(f.stat().st_size for f in d.rglob('*') if f.is_file()),passed=True))
    (dest/'summary.json').write_text(json.dumps(result,indent=2)+'\n')
    print('Passed all seven suites. See',dest/'summary.json')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('new_output_directory',type=Path)
    run(p.parse_args().new_output_directory)
