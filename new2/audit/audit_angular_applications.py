#!/usr/bin/env python3
"""Check exact closed residual inclusion on every actual angular DAG use.

This does not rerun native arithmetic. It restricts already fresh native
residuals to the actual node-parent intersections, then verifies their inclusion
in the originally allowed residual union. Full-root and application-scoped
claims are reported separately. Missing native results never count as passes.
"""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
import argparse,hashlib,json

HERE=Path(__file__).resolve().parent
BASE=HERE.parents[1]

def sha(data):return hashlib.sha256(data).hexdigest()

def canonical(row):
    return sha(json.dumps(row,sort_keys=True,separators=(',',':')).encode())

def Q(box):
    return tuple(int(v) if j<2 else F(v) for j,v in enumerate(box))

def intersect(v,w):
    z=tuple((max if j%2==0 else min)(v[j],w[j]) for j in range(8))
    return z if all(z[j]<=z[j+1] for j in (0,2,4,6)) else None

def contains_union(v,holes):
    for degree in range(v[0],v[1]+1):
        active=[q[2:] for q in holes if q[0]<=degree<=q[1]]
        for q in active:
            if all(q[j]<=v[j+2]<=v[j+3]<=q[j+1] for j in (0,2,4)):
                break
        else:
            def axis(boxes,j):
                if not boxes:return False
                if j==6:return True
                lo,hi=v[j+2:j+4]
                edges={lo,hi}
                for q in boxes:
                    edges.update(x for x in q[j:j+2] if lo<=x<=hi)
                edges=sorted(edges)
                points=edges+[(a+b)/2 for a,b in zip(edges,edges[1:])]
                return all(axis([q for q in boxes if q[j]<=x<=q[j+1]],j+2) for x in points)
            if not axis(active,0):return False
    return True

def strbox(v):return [str(x) for x in v]

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--package',type=Path,default=BASE/'new2/angular_disabled')
    parser.add_argument('--output',type=Path,default=HERE/'angular_application_audit.json')
    parser.add_argument('--applications',type=Path,default=HERE/'angular_applications.jsonl')
    parser.add_argument('--allow-incomplete',action='store_true',
                        help='Report a partial research checkpoint without failing.')
    args=parser.parse_args()
    input_bytes=(args.package/'inputs.json').read_bytes()
    records=json.loads(input_bytes)
    indexed={r['id']:r for r in records}
    assert len(indexed)==447
    apps_path=args.applications
    app_bytes=apps_path.read_bytes()
    apps=defaultdict(list)
    for line in app_bytes.splitlines():
        a=json.loads(line)
        if a['id'] in indexed:apps[a['id']].append(a)
    assert sum(map(len,apps.values()))==1366
    fresh={}
    file_hashes={}
    for path in sorted(args.package.glob('results_*.jsonl')):
        data=path.read_bytes();file_hashes[path.name]=sha(data)
        for line in data.splitlines():
            if not line.endswith(b'}'):continue
            r=json.loads(line)
            assert r['id'] in indexed
            assert r['id'] not in fresh,('duplicate native result',r['id'])
            assert r['root']==indexed[r['id']]['record']['root']
            assert r['old_pending']==indexed[r['id']]['record']['pending']
            assert 'angular integral' not in r['fresh']['methods']
            assert all(not c['passed'] for c in r['replacement_calls'])
            fresh[r['id']]=r
    refinements={}
    manifest_sha=sha((args.package/'manifest.json').read_bytes())
    refiner_path=args.package/'refine_residuals.py'
    refiner_sha=sha(refiner_path.read_bytes()) if refiner_path.exists() else None
    refinement_count=0
    from collections import Counter
    for path in sorted(args.package.glob('refinement_*.jsonl')):
        data=path.read_bytes();file_hashes[path.name]=sha(data)
        for line in data.splitlines():
            if not line.endswith(b'}'):continue
            r=json.loads(line);base=fresh[r['id']]
            assert r['base_result_sha256']==canonical(base)
            assert r['base_manifest_sha256']==manifest_sha
            assert r['refiner_sha256']==refiner_sha
            assert r['index']==base['index'] and not r['new_peak_imported']
            pending=[Q(v) for v in base['fresh']['pending']]
            old=[Q(v) for v in base['old_pending']]
            assert len(r['stages'])<=r['rounds']
            for stage in r['stages']:
                jobs=[v for v in pending if not contains_union(v,old)]
                keep=[v for v in pending if contains_union(v,old)]
                assert Counter(jobs)==Counter(Q(z['root']) for z in stage)
                for z in stage:
                    child=z['fresh']
                    assert 'angular integral' not in child['methods']
                    assert child['certified']==(not child['pending'])
                    keep.extend(Q(v) for v in child['pending'])
                pending=list(dict.fromkeys(keep))
            assert set(pending)==set(Q(v) for v in r['pending'])
            checks=[contains_union(Q(v),old) for v in r['pending']]
            assert checks==r['containment'] and all(checks)==r['passed']
            refinement_count+=1
            if r['passed']:refinements[r['id']]=(r,path.name)
    results=[];nraw=nphysical=ntotal=0
    base_fullpass=fullpass=0
    selected_stages=Counter()
    for ident,r in sorted(fresh.items()):
        old=[Q(q) for q in r['old_pending']]
        pending=[Q(q) for q in r['fresh']['pending']]
        base_full=all(contains_union(v,old) for v in pending)
        assert base_full==r['passed'],('full-root status mismatch',ident)
        base_fullpass+=base_full
        selected=None
        if not base_full and ident in refinements:
            chosen,path=refinements[ident]
            pending=[Q(v) for v in chosen['pending']]
            selected=dict(file=path,sha256=canonical(chosen),
                          depth=chosen['depth'],rounds=chosen['rounds'],
                          stages=len(chosen['stages']))
            selected_stages[len(chosen['stages'])]+=1
        full=all(contains_union(v,old) for v in pending)
        fullpass+=full
        ar=[]
        for app in apps[ident]:
            raw=Q(app['box'])
            physical=app.get('physical')
            phys=None if physical is None else Q(physical['box_rational'])
            raw_bad=[];phys_bad=[];raw_n=phys_n=0
            for v in pending:
                z=intersect(v,raw)
                if z is not None:
                    raw_n+=1
                    if not contains_union(z,old):raw_bad.append(strbox(z))
                if phys is not None:
                    z=intersect(v,phys)
                    if z is not None:
                        phys_n+=1
                        if not contains_union(z,old):phys_bad.append(strbox(z))
            rawpass=not raw_bad;physpass=not phys_bad
            nraw+=rawpass;nphysical+=physpass;ntotal+=1
            ar.append(dict(N=app['N'],node=app['node'],rule=app['rule'],
                raw_domain=strbox(raw),physical_domain=None if phys is None else strbox(phys),
                passed_raw=rawpass,passed_physical=physpass,
                fresh_intersections_raw=raw_n,fresh_intersections_physical=phys_n,
                failed_raw=raw_bad,failed_physical=phys_bad))
        results.append(dict(id=ident,index=r['index'],
          base_full_root_passed=base_full,full_root_passed=full,
          selected_refinement=selected,
          all_actual_raw_passed=all(a['passed_raw'] for a in ar),
          all_actual_physical_passed=all(a['passed_physical'] for a in ar),
          applications=ar))
    complete=len(fresh)==447
    out=dict(complete_native_results=complete,expected_sources=447,
      available_sources=len(fresh),full_root_passed=fullpass,
      base_full_root_passed=base_fullpass,
      additional_sources_proved_by_refinement=fullpass-base_fullpass,
      refinements_independently_checked=refinement_count,
      selected_refinement_stages=dict(selected_stages),
      expected_applications=1366,available_applications=ntotal,
      raw_applications_passed=nraw,physical_applications_passed=nphysical,
      application_scoped_proof_complete=complete and nphysical==1366,
      source_scoped_physical_passed=sum(r['all_actual_physical_passed'] for r in results),
      input_sha256=sha(input_bytes),applications_sha256=sha(app_bytes),
      native_result_sha256=file_hashes,
      verifier_sha256=sha(Path(__file__).read_bytes()),
      distribution_note='Portable locators and minimal 447-family application data; mathematical checks unchanged.',
      scope='Fresh residual restriction to exact closed DAG node-parent intersections; original geometry is unchanged. Physical clipping uses only already-proved global bounds.',
      missing_ids=sorted(set(indexed)-set(fresh)),records=results)
    args.output.write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k not in ('records','missing_ids','native_result_sha256')},indent=2))
    if not args.allow_incomplete:
        assert out['application_scoped_proof_complete'],(
            'Incomplete closed application coverage',
            out['available_sources'],out['physical_applications_passed'])

if __name__=='__main__':main()
