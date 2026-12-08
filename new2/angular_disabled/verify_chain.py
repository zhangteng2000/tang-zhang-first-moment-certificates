#!/usr/bin/env python3
"""Independent exact coverage audit of the no-angular two-stage replay.

This checks identities, hashes, every closed face of the residual union,
and that no second-stage input was omitted. It does not replace rerunning
the retained native arithmetic; run.py/refine_residuals.py provide that replay.
"""
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
import argparse,hashlib,json
HERE=Path(__file__).resolve().parent

def canonical(r):return hashlib.sha256(json.dumps(r,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def boxkey(b):
    assert len(b)==8 and isinstance(b[0],int) and isinstance(b[1],int) and b[0]<=b[1]
    q=tuple(F(z) for z in b)
    assert all(q[j]<=q[j+1] for j in (2,4,6))
    return q

def contained(v,holes):
    v=boxkey(v);holes=list(map(boxkey,holes))
    for N in range(int(v[0]),int(v[1])+1):
        cells=[q[2:] for q in holes if q[0]<=N<=q[1]]
        def axis(boxes,j):
            if not boxes:return False
            if j==6:return True
            if any(all(b[k]<=v[k+2] and v[k+3]<=b[k+1] for k in range(j,6,2)) for b in boxes):return True
            low,high=v[j+2:j+4];edges={low,high}
            for b in boxes:edges.update(q for q in b[j:j+2] if low<=q<=high)
            edges=sorted(edges);samples=edges+[(l+h)/2 for l,h in zip(edges,edges[1:])]
            return all(axis([b for b in boxes if b[j]<=q<=b[j+1]],j+2) for q in samples)
        if not axis(cells,0):return False
    return True

def verify_refinement(r,base,manifest_sha,refiner_sha):
    assert r['base_result_sha256']==canonical(base)
    assert r['base_manifest_sha256']==manifest_sha and r['refiner_sha256']==refiner_sha
    assert r['id']==base['id'] and r['index']==base['index'] and not r['new_peak_imported']
    assert len(r['stages'])<=r['rounds']
    pending=base['fresh']['pending'];holes=base['old_pending']
    for stage in r['stages']:
        jobs=[q for q in pending if not contained(q,holes)]
        keep=[q for q in pending if contained(q,holes)]
        assert Counter(map(boxkey,jobs))==Counter(boxkey(q['root']) for q in stage),('missing refinement input',r['index'])
        for item in stage:
            child=item['fresh'];assert child['certified']==(not child['pending'])
            assert 'angular integral' not in child['methods']
            keep.extend(child['pending'])
        pending=list({boxkey(q):q for q in keep}.values())
    assert set(map(boxkey,pending))==set(map(boxkey,r['pending']))
    checks=[contained(q,holes) for q in r['pending']]
    assert checks==r['containment'] and r['passed']==all(checks)
    return r['passed']

def main():
    p=argparse.ArgumentParser();p.add_argument('--coverage-only',action='store_true',help='Check the closed coverage chain without requiring the original runtime binaries');p.add_argument('--allow-incomplete',action='store_true');p.add_argument('--output',type=Path,default=HERE/'verification.json');a=p.parse_args()
    m=json.loads((HERE/'manifest.json').read_text());msha=hashlib.sha256((HERE/'manifest.json').read_bytes()).hexdigest()
    for rel,digest in m['files'].items():
        if a.coverage_only and (rel.startswith('runtime/') or rel.startswith('python_deps/')):continue
        assert hashlib.sha256((HERE/rel).read_bytes()).hexdigest()==digest,('frozen file changed',rel)
    inputs=json.loads((HERE/'inputs.json').read_text());assert len(inputs)==447 and len({r['id'] for r in inputs})==447
    rows={};sources={}
    for path in sorted(HERE.glob('results_*.jsonl')):
        for r in map(json.loads,path.open()):
            i=r['index'];assert i not in rows and 0<=i<447
            original=inputs[i]['record'];assert r['id']==inputs[i]['id']
            assert r['root']==original['root'] and r['settings']==original['settings'] and r['old_pending']==original['pending']
            assert r['settings']['target']==[1,1]
            assert r['manifest_sha256']==msha and r['wrapper_sha256']==m['files']['run.py']
            assert not r['new_peak_imported'] and all(not c['passed'] for c in r['replacement_calls'])
            assert 'angular integral' not in r['fresh']['methods']
            assert r['fresh']['certified']==(not r['fresh']['pending'])
            checks=[contained(q,r['old_pending']) for q in r['fresh']['pending']]
            assert checks==r['containment'] and r['passed']==all(checks)
            rows[i]=r;sources[i]=path.name
    refiner_sha=hashlib.sha256((HERE/'refine_residuals.py').read_bytes()).hexdigest();refinements={};checked_refinements=0
    for path in sorted(HERE.glob('refinement_*.jsonl')):
        for r in map(json.loads,path.open()):
            assert r['index'] in rows
            passed=verify_refinement(r,rows[r['index']],msha,refiner_sha);checked_refinements+=1
            if passed:refinements[r['index']]=(r,path.name)
    successes={i for i,r in rows.items() if r['passed']}|set(refinements)
    missing=sorted(set(range(447))-set(rows));unproved=sorted(set(rows)-successes)
    selected=[];calls=0;nodes=0
    for i,r in sorted(rows.items()):
        calls+=len(r['replacement_calls']);nodes+=r['fresh']['nodes']
        item=dict(index=i,id=r['id'],base_file=sources[i],base_result_sha256=canonical(r),base_passed=r['passed'])
        if not r['passed'] and i in refinements:
            q,path=refinements[i];calls+=q['disabled_calls'];nodes+=q['nodes'];item.update(refinement_file=path,refinement_sha256=canonical(q),refinement_depth=q['depth'],refinement_rounds=q['rounds'],stages_used=len(q['stages']))
        selected.append(item)
    report=dict(passed=not missing and not unproved,claims_expected=447,claims_completed=len(rows),claims_proved=len(successes),first_stage_passed=sum(r['passed'] for r in rows.values()),refinements_checked=checked_refinements,refinements_selected=sum(not rows[i]['passed'] for i in refinements),missing_indices=missing,unproved_indices=unproved,actual_DAG_applications=sum(q['DAG_application_count'] for q in inputs),recorded_disabled_angular_calls=calls,retained_arithmetic_nodes=nodes,refinements_by_stages=dict(sorted(Counter(z.get('stages_used',0) for z in selected if not z['base_passed'] and 'stages_used' in z).items())),runtime_sources_verified=not a.coverage_only,scope='All 447 full source roots; no restriction to their actual DAG intersections',new_peak_imported=False,weighted_angular_family_unchanged=True,manifest_sha256=msha,wrapper_sha256=m['files']['run.py'],refiner_sha256=refiner_sha,verifier_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),selected=selected)
    a.output.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='selected'},sort_keys=True))
    if not a.allow_incomplete:assert report['passed'],('incomplete no-angular replacement',missing,unproved)
if __name__=='__main__':main()
