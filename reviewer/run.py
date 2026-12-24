"""Run a positive and a deliberately mismatched BCP check on a water cluster."""
import json,sys,subprocess
from pathlib import Path
base=Path(__file__).resolve().parents[1]
def run(filename,code,expected):
    cmd=[sys.executable,'-m','waveledger','cross-verify','reviewer/'+filename]
    proc=subprocess.run(cmd,cwd=base,capture_output=True,text=True,check=False)
    if proc.returncode!=code: raise RuntimeError((cmd,proc.stdout,proc.stderr))
    result=json.loads(proc.stdout)
    row=result['bcps'][0]
    if result['ok']!=expected or row['checks']['endpoints_ok']!=expected or row['independent_endpoints']!=[2,4]:
        raise ValueError(row)
    print(filename,'exit',code,'endpoints',row['independent_endpoints'],'ok',result['ok'])
run('reference.json',0,True)
run('wrong-pair.json',1,False)
