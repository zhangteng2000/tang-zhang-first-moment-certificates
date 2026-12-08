"""Run the supplied scalar C++ interval checkers from prebuilt, fingerprinted source files."""
import argparse,hashlib,json,math,subprocess,sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic

root=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'upstream_checked'))
import fixed_degrees as supplied

def jobs(kind,selected,src):
    for filename in supplied.HASHES:supplied.source_inputs(src,filename)
    middle=json.loads((src/'middle.json').read_text());boundary=json.loads((src/'boundary.json').read_text())
    assert len(middle)==1207 and {tuple(v[:2]) for v in middle}=={(k,j) for k in range(15,61) for j in range(31) if k*j<1024}
    assert len(boundary)==900 and {tuple(v[:3]) for v in boundary}=={(i,j,k) for i in range(6) for j in range(15) for k in range(10)}
    fragments={tuple(r[:4]):r[4:] for r in json.loads((src/'fragments.json').read_text())}
    overrides={(n,g,tuple(key)):(prog,params) for n,g,key,prog,params in supplied.OVERRIDES}
    for n in ([0] if kind=='base' else selected):
        schedule=[];seen=set();counts=[]
        for g,grid,data in [('m','m',middle),('b','b',boundary)]:
            num=0
            for row in data:
                L,H=row[-2:]
                if kind!='base' and L<=n<=H:continue
                num+=1;fixed=L if kind=='base' else n
                for key,program,args in supplied.base_commands(src,fixed,grid,row,fragments):
                    if kind=='base':
                        if g=='b' or program in ('angleK80','angleKa80','angerestr'):args[2:4]=[L,H]
                        else:args[6:8]=[f'{1/math.sqrt(L)+1.e-10:.12f}',f'{1/math.sqrt(H)-1.e-10:.12f}']
                    elif (n,g,key) in overrides:
                        program,args=overrides[(n,g,key)];seen.add((n,g,key))
                    schedule.append([n,g,list(key),program,args])
            counts.append(num)
        if kind!='base':
            assert counts==[134,14] and len(schedule)==178 and seen=={v for v in overrides if v[0]==n}
        yield from schedule

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('kind',choices=['base','fixed']);p.add_argument('dest',type=Path)
    p.add_argument('--workers',type=int,default=2);p.add_argument('--degrees',type=int,nargs=2,default=[80,89]);o=p.parse_args()
    from grid_binaries import prepare_grid_binaries
    executable_dir=prepare_grid_binaries(root)
    source=root/'upstream_checked'/'sources'/'cutoff-91';o.dest.parent.mkdir(parents=True,exist_ok=True)
    alljobs=list(jobs(o.kind,range(o.degrees[0],o.degrees[1]+1),source))
    def key(job):return hashlib.sha256(json.dumps(job,separators=(',',':')).encode()).hexdigest()
    before={row['key'] for line in (o.dest.read_text().splitlines() if o.dest.is_file() else []) if line.endswith('}') and (row:=json.loads(line))['closed']}
    def run(job):
        t=monotonic();n,g,cell,prog,args=job
        result=subprocess.run([str(executable_dir/(prog+'.exe')),*map(str,args)],capture_output=True,text=True)
        last=result.stdout.rstrip().splitlines()[-1:] or ['']
        good=result.returncode==0 and not result.stderr.strip() and last[0].endswith(('open 0','open=0'))
        if not good:raise RuntimeError((job,result.returncode,result.stdout[-400:],result.stderr[-300:]))
        return dict(key=key(job),degree=n,grid=g,cell=cell,program=prog,args=args,closed=True,last=last[0],seconds=monotonic()-t)
    pending=[job for job in alljobs if key(job) not in before];print('remaining',len(pending),'of',len(alljobs),flush=True)
    with ThreadPoolExecutor(max_workers=o.workers) as pool:
        for j,row in enumerate(pool.map(run,pending)):
            with o.dest.open('a') as out:out.write(json.dumps(row)+'\n')
            if j%100==0:print(j,row['degree'],row['cell'],flush=True)
    assert {key(job) for job in alljobs}<={json.loads(t)['key'] for t in o.dest.read_text().splitlines() if json.loads(t)['closed']}
    print('verified',len(alljobs),flush=True)
