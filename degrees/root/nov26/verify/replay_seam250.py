"""Replay the 57 archival slab proofs of the N=250..300 transition."""
import json,shlex,subprocess,sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
base=Path(__file__).resolve().parent
witnesses=json.loads((base/'seam250-witnesses.json').read_text())
for prog in {w['executable'] for w in witnesses}:
    subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off',str(base/(prog+'.cpp')),'-o',str(base/(prog+'-verify'))],check=True)
def run(w):
    exe=base/(w['executable']+'-verify')
    params=[w['k'],w['j'],0,w['panels'],w['depth'],0,'.063246','.05773','.9',w['a_hi']]
    result=subprocess.run([str(exe),*map(str,params)],capture_output=True,text=True,check=True)
    if not result.stdout.strip().endswith(' open=0') or result.stderr:raise ValueError(params)
    return result.stdout+f"END {w['k']} {w['j']} 0\n"
with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 2) as pool:
    for log in pool.map(run,witnesses):print(log,end='',flush=True)
