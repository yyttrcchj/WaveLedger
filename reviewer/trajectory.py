"""Compare local and multistart flags on two intact ORCA histories."""
import json
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from waveledger.correspondence import track_path_correspondence as released

def frames(file):
    lines=file.read_text().splitlines()
    start=0
    while start<len(lines):
        n=int(lines[start])
        rows=[s.split() for s in lines[start+2:start+2+n]]
        if len(rows)!=n or any(len(r)<4 for r in rows):
            raise ValueError(f"Incomplete frame on line {start+1}")
        yield dict(elements=[r[0] for r in rows],
                   coordinates=[[float(v) for v in r[1:4]] for r in rows])
        start+=n+2

def compare(name,expected):
    data=list(frames(HERE/(name+'.xyz')))
    a=released(data,tau_margin=.05)['frames'][1:]
    b=released(data,tau_margin=.05,audit_multistart=True)['frames'][1:]
    aa=[r['status']=='ambiguous' for r in a]
    bb=[r['status']=='ambiguous' for r in b]
    if aa!=[False]*len(expected) or bb!=expected:
        raise RuntimeError((name,aa,bb))
    if any(i['indices_1based']!=j['indices_1based'] for i,j in zip(a,b)):
        raise RuntimeError(name+' selected map changed')
    print(name, 'frames',len(data),'local flags',sum(aa),'expanded flags',sum(bb),'same selected maps')

if __name__=='__main__':
    for name,expected in json.loads((HERE/'flags.json').read_text()).items():
        compare(name,expected)
