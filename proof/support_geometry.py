"""Exact restriction and safe enlargement of the residual of an interval rule."""
from verify_cover_dag import good,inside,overlap


def supports(root, holes, arithmetic):
    if len(root)!=8 or root[0]!=root[1] or not good(root[2:]):return False
    if arithmetic.get('settings',{}).get('target')!=[1,1]:return False
    source=arithmetic['root']
    if len(source)!=8 or not source[0]<=root[0]<=source[1] or not inside(root[2:],source[2:]):return False
    if bool(arithmetic['certified'])!=bool(not arithmetic['pending']):return False
    if any(len(h)!=8 or h[:2]!=root[:2] or not good(h[2:]) or not inside(h[2:],root[2:]) for h in holes):return False
    for v in arithmetic['pending']:
        if not v[0]<=root[0]<=v[1]:continue
        common=overlap(v[2:8],root[2:])
        if common is not None and not any(inside(common,h[2:]) for h in holes):return False
    return True
