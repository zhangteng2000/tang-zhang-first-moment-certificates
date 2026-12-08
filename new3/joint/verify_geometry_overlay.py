#!/usr/bin/env python3
"""Check all original closed geometry DAGs with the new weighted-use overlay.

No old weighted arithmetic module is imported or called. Weighted exclusion
is supplied only at reachable node-parent intersections, by the complete
new application family. Non-weighted arithmetic keeps its previously
verified obligations; this script preserves its original geometry checks.
"""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from types import SimpleNamespace
import argparse
import hashlib
import importlib.abc
import json
import math
import re
import sys

BASE=Path(__file__).resolve().parents[2]
JOINT=Path(__file__).resolve().parent
WEIGHTED='weighted-angular-rational-1'


class ForbidOldWeighted(importlib.abc.MetaPathFinder):
    def __init__(self):self.attempts=0
    def find_spec(self,fullname,path=None,target=None):
        if fullname=='weighted_radial_exact' or fullname.startswith('weighted_radial_exact.'):
            self.attempts+=1
            raise ImportError('old weighted arithmetic is forbidden in the replacement overlay')
        return None


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def numbers(values):
    assert all(isinstance(value,(int,float,F)) and not isinstance(value,bool)
               and math.isfinite(value) for value in values)
    return tuple(F(value) for value in values)


def good(box):return len(box)==6 and all(box[j]<=box[j+1] for j in (0,2,4))
def inside(box,outer):return all(outer[j]<=box[j] and box[j+1]<=outer[j+1] for j in (0,2,4))


def overlap(box,outer):
    result=tuple((max if index%2==0 else min)(box[index],outer[index]) for index in range(6))
    return result if good(result) else None


def complement(box,cut):
    current=list(box);result=[]
    for index in (0,2,4):
        if current[index]<cut[index]:
            piece=current.copy();piece[index+1]=cut[index];result.append(tuple(piece));current[index]=cut[index]
        if current[index+1]>cut[index+1]:
            piece=current.copy();piece[index]=cut[index+1];result.append(tuple(piece));current[index+1]=cut[index+1]
    return result


def native_entries(path):
    lines=path.read_text(encoding='ascii').splitlines()
    assert len(lines)>=2
    degree=int(path.stem)
    match=re.fullmatch(r'RESULT N=(\d+)\.\.(\d+) open=(\d+)',lines[-2])
    assert match and (int(match[1]),int(match[2]))==(degree,degree), 'invalid native summary'
    opened=int(match[3]);status=int(lines[-1].split()[0].split('=')[1])
    assert status==(2 if opened else 0), 'invalid native status'
    rectangles=[]
    for line in lines:
        if not line.startswith('GAP '):continue
        fields=line.split()
        assert len(fields)==6 and int(fields[1])==degree
        values=numbers([float.fromhex(value) for value in fields[2:]])
        assert 0<=values[0]<values[1]<=1 and 0<values[2]<=values[3]
        rectangles.append(values)
    assert len({rectangle[:2] for rectangle in rectangles})==opened, 'missing native interval'
    return rectangles


def claim_key(record):
    """Independent canonical claim fingerprint; no arithmetic interpretation."""
    claim={name:record[name] for name in ('root','band','settings','certified')}
    claim['pending']=sorted(set(tuple(box[:8]) for box in record['pending']))
    for name in ('rational_certificate','partition_cut','methods','nodes'):
        if name in record:claim[name]=record[name]
    if 'arithmetic' in record:claim['arithmetic']=[claim_key(child) for child in record['arithmetic']]
    if 'underlying' in record:claim['underlying']=claim_key(record['underlying'])
    return hashlib.sha256(json.dumps(claim,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()


def weighted_members(record,path=()):
    if record.get('settings',{}).get('algorithm')==WEIGHTED:yield path
    for index,child in enumerate(record.get('arithmetic',())):
        yield from weighted_members(child,path+('arithmetic',index))
    if 'underlying' in record:yield from weighted_members(record['underlying'],path+('underlying',))


def check_dag(ledger,native,application_index,covered_ids):
    version=ledger['version'];assert version in (1,2)
    N=ledger['N'];assert type(N) is int
    target=F(*ledger['target'])
    native_path=native/f'{N}.txt'
    assert sha(native_path)==ledger['native_sha256'], 'changed native transcript'
    rectangles=native_entries(native_path);roots=ledger['rectangles']
    assert len(rectangles)==len(roots), 'native rectangle count'
    rules=[]
    for rule in ledger['primitive_rules']:
        parent=numbers(rule['parent']);holes=[numbers(box) for box in rule['holes']]
        assert len(parent)==8 and parent[0]<=N<=parent[1] and good(parent[2:])
        for hole in holes:
            assert len(hole)==8 and parent[0]<=hole[0]<=hole[1]<=parent[1]
            assert good(hole[2:]) and inside(hole[2:],parent[2:])
        record=rule.get('record');algorithm=None;source_id=None;embedded=()
        if record is not None:
            record_target=F(*record.get('settings',{}).get('target',[1,1]))
            band=numbers(record['band'])
            assert record_target==target and bool(record['certified'])==bool(not record['pending'])
            def same(original,canonical):
                original=numbers(original)
                if len(original)>=8:return original[:8]==canonical
                return (len(original)==4 and band==canonical[:2] and original==canonical[2:6]
                        and canonical[6]<=-target<=target<=canonical[7])
            assert same(record['root'],parent), 'rule root identity'
            assert len(set(holes))==len(set(numbers(box[:8]) for box in record['pending']))
            assert all(any(same(original,hole) for hole in holes) for original in record['pending'])
            if 'partition_cut' in record:
                cut=numbers(record['partition_cut'])
                assert parent[0]==parent[1] and good(cut) and inside(cut,parent[2:])
                pieces={cut,*complement(parent[2:],cut)}
                assert set(holes)=={(parent[0],parent[1],*piece) for piece in pieces}
            algorithm=record.get('settings',{}).get('algorithm')
            embedded=tuple(path for path in weighted_members(record) if path)
            if algorithm==WEIGHTED:source_id=claim_key(record)
        rules.append(dict(parent=parent[2:],holes={hole[2:] for hole in holes if hole[0]<=N<=hole[1]},
                          algorithm=algorithm,source_id=source_id,embedded_weighted=embedded))
    boxes=[]
    for index,(coordinates,rule_id,children) in enumerate(ledger['nodes']):
        box=numbers(coordinates)
        assert good(box) and type(rule_id) is int and 0<=rule_id<len(rules)
        assert all(type(child) is int and 0<=child<index for child in children), 'invalid DAG edge'
        rule=rules[rule_id];part=overlap(box,rule['parent'])
        assert part is not None, 'disjoint primitive application'
        required=set(complement(box,part))
        required.update(intersection for hole in rule['holes'] if (intersection:=overlap(part,hole)) is not None)
        supplied={boxes[child] for child in children}
        if version==1:
            assert required==supplied, ('uncovered closed boundary',N,index)
        else:
            assert all(any(inside(piece,outer) for outer in supplied) for piece in required), ('missing closed child',N,index)
            # A reused child may be a larger previously certified box. As in
            # the original version-2 checker, each supplied child must contain
            # at least one required piece; it need not lie inside that piece.
            assert all(any(inside(piece,outer) for piece in required) for outer in supplied), ('unjustified child',N,index)
        boxes.append(box)
    reachable=set();todo=[]
    for root in roots:
        if root is not None:
            assert type(root) is int and 0<=root<len(boxes)
            todo.append(root)
    while todo:
        node=todo.pop()
        if node in reachable:continue
        reachable.add(node);todo.extend(ledger['nodes'][node][2])
    weighted_uses=[];nonweighted_uses=0
    for node in sorted(reachable):
        rule_id=ledger['nodes'][node][1];rule=rules[rule_id]
        assert not rule['embedded_weighted'], ('unhandled embedded weighted arithmetic',N,rule_id,node)
        if rule['algorithm']!=WEIGHTED:
            nonweighted_uses+=1
            continue
        key=(N,rule_id,node)
        assert key in application_index, ('missing weighted application binding',key)
        application=application_index[key]
        part=overlap(boxes[node],rule['parent'])
        assert part==application['box'], ('weighted application domain mismatch',key)
        assert rule['source_id']==application['source_id'], ('weighted source identity mismatch',key)
        weighted_uses.append(application['application_id'])
        # A parent-domain certificate is deliberately never issued here.
        assert application['application_id'] in covered_ids, ('weighted application not newly certified',key)
    A=F(1667,5000);Y=F(21,20);top=target**2+(N-1)*(target-F(1,2))**2
    certified_native_roots=0
    for index,((al,ah,sl,sh),node) in enumerate(zip(rectangles,roots)):
        exact=(max(A,al),ah,max(Y,sl),min(top,sh),-target,target)
        if not good(exact):continue
        assert type(node) is int and 0<=node<len(boxes) and inside(exact,boxes[node]), ('native root not covered',N,index)
        certified_native_roots+=1
    return dict(N=N,target=str(target),native_rectangles=len(rectangles),certified_native_roots=certified_native_roots,
                proof_nodes=len(boxes),reachable_nodes=len(reachable),primitive_rules=len(rules),
                reachable_weighted_applications=len(weighted_uses),reachable_nonweighted_applications=nonweighted_uses,
                native_sha256=sha(native_path)),weighted_uses


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--proof',type=Path,default=BASE/'supplement/proof')
    parser.add_argument('--native',type=Path)
    parser.add_argument('--ledgers',type=Path)
    parser.add_argument('--application-manifest',type=Path,default=JOINT/'application_arithmetic/closed_cover_manifest.json')
    parser.add_argument('--inventory',type=Path,default=JOINT/'weighted_application_inputs')
    parser.add_argument('--source-inventory',type=Path,default=JOINT/'weighted_complete_inputs')
    parser.add_argument('--family-output',type=Path)
    parser.add_argument('--prior-report',type=Path,action='append',default=[])
    parser.add_argument('--output',type=Path,required=True)
    options=parser.parse_args()
    assert 'weighted_radial_exact' not in sys.modules, 'old weighted module was already loaded'
    guard=ForbidOldWeighted();sys.meta_path.insert(0,guard)
    from verify_application_family import verify as verify_family
    family_options=SimpleNamespace(inventory=options.inventory,source_inventory=options.source_inventory,
                                   proof=options.proof,manifest=options.application_manifest,require_arithmetic=True)
    family=verify_family(family_options)
    assert family['status']=='COMPLETE_ACTUAL_WEIGHTED_APPLICATION_COVER'
    assert family['independent_arithmetic_complete'] and family['covered_actual_applications']==4382
    family_path=options.family_output or options.output.with_name(options.output.stem+'_family.json')
    family_path.write_text(json.dumps(family,indent=2)+'\n')
    mapping=json.loads((options.inventory/'mapping.json').read_text())
    applications={};covered=set()
    for root in mapping.values():
        box=numbers(root['root'][2:])
        for use in root['applications']:
            key=(use['N'],use['rule'],use['node'])
            assert key not in applications
            applications[key]=dict(**use,box=box)
            covered.add(use['application_id'])
    assert len(applications)==len(covered)==4382
    native=options.native or options.proof/'slabs_duhamel_1_1_80_3'
    ledgers=options.ledgers or options.proof/'geometry_dags'
    paths=sorted(ledgers.glob('*.json'),key=lambda path:int(path.stem))
    assert [int(path.stem) for path in paths]==list(range(20,80)), 'incomplete 60-degree geometry scope'
    degrees=[];used=[];dag_hashes={}
    for path in paths:
        digest=sha(path);dag=json.loads(path.read_bytes());N=dag['N']
        assert digest==family['inventory']['original_dag_sha256'][str(N)], 'geometry differs from application inventory'
        result,applications_used=check_dag(dag,native,applications,covered)
        degrees.append(result);used.extend(applications_used);dag_hashes[str(N)]=digest
    assert len(used)==len(set(used))==4382 and set(used)==covered, 'not every new application is used exactly once'
    assert guard.attempts==0 and 'weighted_radial_exact' not in sys.modules
    prior=[dict(path=str(path),sha256=sha(path)) for path in options.prior_report]
    report=dict(status='ALL_60_GEOMETRY_DAGS_WITH_NEW_WEIGHTED_OVERLAY_VERIFIED',
                degrees_verified=len(degrees),weighted_actual_applications=4382,weighted_source_identities=2993,
                weighted_parent_domains_certified_by_overlay=0,
                proof_nodes=sum(row['proof_nodes'] for row in degrees),
                native_rectangles=sum(row['native_rectangles'] for row in degrees),
                reachable_nonweighted_applications=sum(row['reachable_nonweighted_applications'] for row in degrees),
                old_weighted_arithmetic_calls=0,old_weighted_module_import_attempts=guard.attempts,
                old_weighted_module_loaded=False,
                weighted_family_report_sha256=sha(family_path),application_manifest_sha256=sha(options.application_manifest),
                application_mapping_sha256=sha(options.inventory/'mapping.json'),
                nonweighted_arithmetic_replayed_here=False,prior_arithmetic_report_bindings=prior,
                dag_sha256=dag_hashes,degree_checks=degrees,verifier_sha256=sha(Path(__file__)),
                scope='All original closed geometry and native-root checks, with fresh independently '
                      'replayed weighted exclusion attached only to all 4382 reachable node-parent '
                      'intersections. Non-weighted arithmetic retains its previously verified '
                      'proof and replacement chains. Unused weighted parent regions receive no certificate.')
    options.output.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({key:value for key,value in report.items() if key not in ('dag_sha256','degree_checks')},indent=2))


if __name__=='__main__':main()
