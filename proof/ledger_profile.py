"""Identify replayable primitives and choose the strongest available proof for each degree."""
from collections import Counter
import json


FROZEN={
    'tag_contact2.dll':'1d561427980f979c2c6cf493b0a3d4165b53bcf0cef9b7bb4289bd69f62789b4',
    'scalar_fast.dll':'c4c8dfa7405e0b7d7791eb569e18c9341ab3446d7625d1b2e97a68ea5c0de689',
    'variance_trace.dll':'fe6f542c4fd6fa250c82aed57995f59341d678cb17c36e1a55e78625653eb8b1',
    'midtrace.dll':'5d19fca34efabcc15357e74c4406facfe19d4f5c32a8ed06790c72354c53c0fb',
    'angulartrace.dll':'0ceba186b213de62d7ff859c27ef08b4ff96523424d7e3e377b6b92d2f41aa05',
}


def modern(row):
    cfg=row.get('settings',{})
    if cfg.get('target')!=[1,1]:return False
    alg=cfg.get('algorithm','')
    if alg=='weighted-angular-rational-1':
        from weighted_radial_exact import verified_record
        return verified_record(row)
    if alg=='projected-support-1':
        from support_geometry import supports
        return supports(row['root'],row['pending'],row['underlying']) and modern(row['underlying'])
    if alg=='native-interval-composition':
        return bool(row.get('arithmetic')) and all(modern(r) for r in row['arithmetic'])
    if alg=='reflected-variance':return cfg.get('binary')==FROZEN['variance_trace.dll']
    if alg=='native-single-box':
        return cfg.get('library')=='tag_contact2.dll' and cfg.get('binary')==FROZEN['tag_contact2.dll']
    if alg=='adaptive-proof-2':required=('tag_contact2.dll','scalar_fast.dll')
    elif alg=='integer-wave-1':required=('tag_contact2.dll','scalar_fast.dll','variance_trace.dll')
    elif alg in ('angular-bridge-1','integrated-split-1','radial-split-1'):
        required=('tag_contact2.dll','variance_trace.dll','midtrace.dll','angulartrace.dll')
    elif alg=='guided-single-1':required=FROZEN
    else:return False
    return all(cfg.get('libraries',{}).get(k)==FROZEN[k] for k in required)


def profile(ledger,folder):
    flags=[modern(r['record']) for r in ledger['primitive_rules']]
    subtree=[]
    for _,r,children in ledger['nodes']:
        subtree.append(flags[r] and all(subtree[j] for j in children))
    kinds=Counter()
    modes=ledger.get('rectangle_modes',['unspecified']*len(ledger['rectangles']))
    if len(modes)!=len(ledger['rectangles']):raise ValueError('different native inputs')
    for node,mode in zip(ledger['rectangles'],modes):
        if node is None:key='exact_prior'
        elif not subtree[node]:key='historical'
        elif folder=='geometry_direct' or mode=='direct':key='direct'
        else:key='modern'
        kinds[key]+=1
    return dict(rectangle_evidence=dict(kinds),legacy_primitive_rules=flags.count(False),
                fully_replayable_subtrees=sum(subtree),all_current_arithmetic=all(subtree))


def select(root,n):
    best=None
    paths=('geometry_direct','geometry_modern','geometry_grafted','geometry_fused','geometry_supported','geometry_combined','geometry_dags')
    for index,folder in enumerate(paths):
        f=root/folder/f'{n}.json'
        if not f.is_file():continue
        ledger=json.loads(f.read_text(encoding='utf8'))
        stats=profile(ledger,folder);k=stats['rectangle_evidence']
        value=(k.get('historical',0),stats['legacy_primitive_rules'],-k.get('direct',0),
               len(ledger['nodes']),index)
        if best is None or value<best[0]:
            best=value,folder,f,ledger,stats
        if folder=='geometry_direct' and stats['all_current_arithmetic']:break
    return best[1:] if best is not None else None
