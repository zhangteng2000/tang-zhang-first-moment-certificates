#!/usr/bin/env python3
"""Independent exact closed-tree audit for weighted.cpp traces.

This reconstructs all input roots, split faces, contraction containments and
pending output. It does not recompute the interval integral or logarithms.
The latter are separate directed-arithmetic replay obligations.
"""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter,defaultdict
import argparse,hashlib,json,math,re

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def parsebox(values):
 return tuple(F(float.fromhex(v)) for v in values)
def good(b):return len(b)==6 and all(b[j]<=b[j+1] for j in (0,2,4))
def inside(b,a):return all(a[j]<=b[j] and b[j+1]<=a[j+1] for j in (0,2,4))
def inputs(path):
 result=[]
 for no,line in enumerate(Path(path).read_text().splitlines(),1):
  if not line.strip():continue
  fields=line.split();assert len(fields)==6,('input field count',no)
  vals=[float(v) for v in fields];assert all(map(math.isfinite,vals)),('nonfinite input',no)
  b=tuple(F(v) for v in vals);assert good(b),('reversed input',no);result.append(b)
 assert result,'empty input'
 return result

def verify_run(N,input_path,trace_path,pending_path=None,origin_ids=None,log_path=None):
 assert 20<=N<=79
 roots=inputs(input_path)
 if origin_ids is None:origin_ids=[str(j+1) for j in range(len(roots))]
 assert len(origin_ids)==len(roots)
 serial=0;job=0;stack=[];pending=[];pending_origins=[];counts=Counter();job_counts=[]
 total_nodes=0;worst=F(0);source_pending=Counter();contractions=0;rejected=[]
 current_nodes=current_leaves=current_rule9=0
 def close_job():
  nonlocal stack,current_nodes,current_leaves,current_rule9
  if job==0:return
  for entry in stack:
   pending.append(entry[2]);pending_origins.append(origin_ids[job-1]);source_pending[origin_ids[job-1]]+=1
  job_counts.append(dict(job=job,nodes=current_nodes,accepted=current_leaves,pending=current_rule9+len(stack)))
  stack=[]
 with Path(trace_path).open() as stream:
  for line_no,line in enumerate(stream,1):
   fields=line.split();assert len(fields)==20,('trace field count',line_no,len(fields))
   j,ident,parent,depth,rule,axis=map(int,fields[:6]);mid=F(float.fromhex(fields[6]));rhs_float=float.fromhex(fields[7]);raw=parsebox(fields[8:14]);post=parsebox(fields[14:20])
   if j!=job:
    assert j==job+1 and j<=len(roots),('job order',line_no,j,job)
    close_job();job=j;serial+=1;stack=[(serial,0,roots[job-1],0)];current_nodes=current_leaves=current_rule9=0
   assert stack,('extra trace row after job closure',line_no)
   expected=stack.pop();assert (ident,parent,raw,depth)==expected,('DFS identity',line_no,(ident,parent,depth),expected[:2]+(expected[3],))
   assert good(raw),('invalid raw box',line_no)
   assert all(raw[k]<=post[k] and post[k+1]<=raw[k+1] for k in (0,2,4)),('expanded contraction',line_no)
   contractions+=raw!=post;total_nodes+=1;current_nodes+=1;counts[rule]+=1
   if rule==0:
    assert good(post) and axis in (0,1,2),('invalid split',line_no)
    k=2*axis;assert post[k]<mid<post[k+1],('noninterior split',line_no)
    left=list(post);right=list(post);left[k+1]=mid;right[k]=mid
    serial+=2;stack.append((serial,ident,tuple(right),depth+1));stack.append((serial-1,ident,tuple(left),depth+1))
   elif rule in (1,2,3,4,5,6):
    assert axis==-1,('accepted node has split axis',line_no)
    current_leaves+=1
    if rule==1:assert post[1]<F(1667,5000) or post[3]<F(21,20),('invalid elementary rejection',line_no)
    if rule==2:
     width=1-post[0]
     assert post[0]>=1-F(1,20*N*N) or (N*width<=F(1,100) and 6*N*(N-1)*width<=4*(post[2]-1)),('invalid rational collar',line_no)
    if rule==3:assert not good(post),('nonempty rule-3 node',line_no)
    if rule in (4,5,6):assert good(post),('empty arithmetic node',line_no)
    if rule==5:
     assert math.isfinite(rhs_float) and rhs_float<1,('noncertifying integral upper bound',line_no)
     worst=max(worst,F(rhs_float))
   elif rule==9:
    assert good(post),('empty pending node',line_no)
    pending.append(post);pending_origins.append(origin_ids[job-1]);source_pending[origin_ids[job-1]]+=1;current_rule9+=1
   else:raise AssertionError(('unknown rule',line_no,rule))
 close_job();assert job==len(roots),('missing input jobs',job,len(roots))
 if pending_path is not None:
  path=Path(pending_path)
  actual=[] if not path.read_text().strip() else inputs(path)
  assert actual==pending,('pending output differs',len(actual),len(pending))
 if log_path is not None:
  seen=[];final=None
  for line in Path(log_path).read_text().splitlines():
   if line.startswith('job '):
    w=line.split();seen.append(dict(job=int(w[1]),nodes=int(w[3]),pending=int(w[5])))
   elif line.startswith('FINAL '):
    w=line.split();final=dict(N=int(w[2]),jobs=int(w[4]),nodes=int(w[6]),leaves=int(w[8]),pending=int(w[10]))
  assert seen==[{k:r[k] for k in ['job','nodes','pending']} for r in job_counts],('job log mismatch',seen,job_counts)
  expected=dict(N=N,jobs=len(roots),nodes=total_nodes,leaves=sum(counts[k] for k in (1,2,3,4,5,6)),pending=len(pending))
  assert final==expected,('final log mismatch',final,expected)
 result=dict(status='COMPLETE' if not pending else 'EXACT_PENDING_COVER',N=N,input_roots=len(roots),nodes=total_nodes,
  accepted_leaves=sum(counts[k] for k in (1,2,3,4,5,6)),split_nodes=counts[0],terminal_pending=counts[9],pending_boxes=len(pending),
  contractions=contractions,integral_leaves=counts[5],max_recorded_upper_bound=str(worst),rules=dict(counts),
  unique_origin_sources=len(set(origin_ids)),origin_sources_with_pending=len(source_pending),
  input_sha256=sha(input_path),trace_sha256=sha(trace_path),
  pending_sha256=sha(pending_path) if pending_path else None,log_sha256=sha(log_path) if log_path else None,
  verifier_sha256=sha(Path(__file__)),
  exact_arithmetic='Python Fraction on exact binary64 endpoint values; no tolerances',
  scope='Exact DFS coverage, closed splitting faces, contraction containment, rational collars and all pending outputs; native interval-integral and logarithmic inequalities are not recomputed by this structural audit.')
 return result,pending,pending_origins

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--N',type=int,required=True);p.add_argument('--input',type=Path,required=True);p.add_argument('--trace',type=Path,required=True);p.add_argument('--pending',type=Path);p.add_argument('--log',type=Path);p.add_argument('--origins',type=Path);p.add_argument('--mapping',type=Path);p.add_argument('--output',type=Path);p.add_argument('--pending-origins',type=Path);p.add_argument('--allow-pending',action='store_true');o=p.parse_args()
 assert not(o.origins and o.mapping)
 origins=None
 if o.origins:origins=json.loads(o.origins.read_text())
 if o.mapping:
  mapping=json.loads(o.mapping.read_text());chosen=sorted(((row['input_line'],key) for key,row in mapping.items() if row['N']==o.N));assert [j for j,k in chosen]==list(range(1,len(chosen)+1));origins=[k for j,k in chosen]
 result,pending,pending_ids=verify_run(o.N,o.input,o.trace,o.pending,origins,o.log)
 if o.pending_origins:o.pending_origins.write_text(json.dumps(pending_ids,indent=2)+'\n')
 rendered=json.dumps(result,indent=2)+'\n'
 if o.output:o.output.write_text(rendered)
 print(rendered,end='')
 if pending and not o.allow_pending:raise SystemExit(1)
if __name__=='__main__':main()
