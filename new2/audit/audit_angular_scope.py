#!/usr/bin/env python3
"""Inventory every accepted oldjoint.angular call in the selected DAG records.

This audits source control flow and recorded successful-method provenance.
It does not rerun native arithmetic for the other primitive families.
"""
from pathlib import Path
from collections import Counter,defaultdict
from fractions import Fraction as F
import argparse,hashlib,json,sys

HERE=Path(__file__).resolve().parent
BASE=HERE.parents[1]
PROOF=BASE/'proof'
sys.path.insert(0,str(PROOF))
from audit_generation_links import key,members


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def overlap(v,w):
    q=[(max if j%2==0 else min)(v[j],w[j]) for j in range(8)]
    return q if all(q[j]<=q[j+1] for j in (0,2,4,6)) else None

def physical(box):
    q=[F(x) for x in box]
    q[2]=max(q[2],F(1667,5000));q[3]=min(q[3],F(1))
    q[4]=max(q[4],F(21,20))
    q[6]=max(q[6],F(0));q[7]=min(q[7],F(1))
    if any(q[j]>q[j+1] for j in (0,2,4,6)):return None
    return {'box_rational':[str(x) for x in q]}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, default=BASE/'reports'/'angular')
    output = parser.parse_args().output_dir
    output.mkdir(parents=True, exist_ok=True)
    targets={r['id'] for r in json.loads((BASE/'new2/angular_disabled/inputs.json').read_text())}
    all_unique={};angular={};angular_top=set();angular_embedded=set();dags={}
    reachable_rules=0;rule_angular_occurrences=0;applications=[]
    for p in sorted((PROOF/'geometry_dags').glob('*.json'),key=lambda p:int(p.stem)):
        ledger=json.loads(p.read_bytes());dags[p.name]=sha(p)
        seen=set();todo=[v for v in ledger['rectangles'] if v is not None]
        while todo:
            k=todo.pop()
            if k in seen:continue
            seen.add(k);todo.extend(ledger['nodes'][k][2])
        by_rule=defaultdict(list)
        for k in sorted(seen):
            box,rid,_=ledger['nodes'][k]
            by_rule[rid].append((k,[ledger['N'],ledger['N'],*box]))
        rids=set(by_rule)
        reachable_rules+=len(rids)
        for rid in rids:
            rule=ledger['primitive_rules'][rid]
            rec=rule['record'];top=key(rec);hit=False
            if top in targets:
                for node,box in by_rule[rid]:
                    cell=overlap(box,rule['parent'])
                    if cell is not None:
                        applications.append(dict(id=top,N=ledger['N'],rule=rid,
                            node=node,box=cell,physical=physical(cell)))
            for child in members(rec):
                ident=key(child);all_unique.setdefault(ident,child)
                if child.get('methods',{}).get('angular integral',0)>0:
                    angular.setdefault(ident,child);hit=True
                    (angular_top if ident==top else angular_embedded).add(ident)
            rule_angular_occurrences+=hit
    assert set(angular)==targets
    applications.sort(key=lambda r:(r['id'],r['N'],r['rule'],r['node']))
    assert len(applications)==1366
    app_path=output/'angular_applications.jsonl'
    app_path.write_text(''.join(json.dumps(r,separators=(',',':'))+'\n'
                                for r in applications), encoding='utf-8', newline='\n')
    oldnewton=BASE/'new/replacements/results.json'
    newton=json.loads(oldnewton.read_text())
    newton_hits=[r['record_sha256'] for r in newton if r['fresh']['methods'].get('angular integral',0)>0]
    sources=['oldjoint.py','cluster_cover.py','hybrid_v2.py','hybrid_cover.py',
             'guided_recheck.py','angular_bridge.py','wave_proof.py','adaptive_v2.py',
             'audit_generation_links.py']
    out=dict(status='COMPLETE_SUCCESSFUL_CALL_INVENTORY',
      scope='Successful acceptance by the specific oldjoint.test.angular primitive in all selected reachable geometry DAG records; not all methods using angular information.',
      original_DAG_count=len(dags),reachable_rule_occurrences=reachable_rules,
      all_unique_records_including_embedded=len(all_unique),
      angular_unique_records=len(angular),angular_top_level_records=len(angular_top),
      angular_embedded_records=len(angular_embedded),
      angular_rule_occurrences=rule_angular_occurrences,
      declared_successful_calls_in_unique_records=sum(r['methods']['angular integral'] for r in angular.values()),
      algorithms=dict(Counter(r['settings']['algorithm'] for r in angular.values())),
      original_ids_match_selected_447=True,
      actual_DAG_applications=len(applications),
      application_data_sha256=sha(app_path),
      verifier_sha256=sha(Path(__file__)),
      distribution_note='Portable locator update and regeneration of the minimal angular-family application data; mathematical checks unchanged.',
      prior_Newton_replacement_records=len(newton),
      prior_Newton_replacement_angular_ids=newton_hits,
      prior_Newton_result_sha256=sha(oldnewton),
      source_sha256={s:sha(PROOF/s) for s in sources},
      DAG_sha256=dags,
      limitations=[
       'Method counters and supplied source transcripts are audited as proof provenance; other native arithmetic was not rerun here.',
       'Other record drivers can call angular and receive failure. Such a failure returns no interval contraction; the only mutable native output is a diagnostic node counter.',
       'Weighted-angular-rational records are a separate family and are retained.',
       'Degree-reduction source programs using other angular estimates are not removed by this inventory.',
       'Removing the oldjoint angular acceptance rule still requires all 447 replacement claims, or all their actual closed applications, to be certified.'])
    (output/'angular_scope_audit.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if not k.endswith('sha256') and k!='limitations'},indent=2))

if __name__=='__main__':main()
