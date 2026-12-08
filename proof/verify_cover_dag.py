"""Independently check a closed-box proof DAG using only the Python standard library."""
import argparse,hashlib,json,math,re
from fractions import Fraction
from pathlib import Path

def entries(path):
    lines=path.read_text(encoding='ascii').splitlines()
    n=int(path.stem);m=re.fullmatch(r'RESULT N=(\d+)\.\.(\d+) open=(\d+)',lines[-2])
    if not m or (int(m[1]),int(m[2]))!=(n,n):raise ValueError('invalid native summary')
    opened=int(m[3]);status=int(lines[-1].split()[0].split('=')[1])
    if status!=(2 if opened else 0):raise ValueError('invalid native return status')
    rects=[]
    for row in lines:
        if row.startswith('GAP '):
            words=row.split()
            if len(words)!=6 or int(words[1])!=n:raise ValueError('incorrect native degree')
            v=tuple(float.fromhex(k) for k in words[2:])
            if not all(map(math.isfinite,v)) or not 0<=v[0]<v[1]<=1 or not 0<v[2]<=v[3]:raise ValueError('invalid native cell')
            rects.append(v)
    if len({r[:2] for r in rects})!=opened:raise ValueError('missing native interval')
    return rects

def good(box):return len(box)==6 and all(map(math.isfinite,box)) and all(box[k]<=box[k+1] for k in (0,2,4))
def inside(box,big):return all(big[k]<=box[k] and box[k+1]<=big[k+1] for k in (0,2,4))
def overlap(box,big):
    v=tuple((max if j%2==0 else min)(box[j],big[j]) for j in range(6))
    return v if good(v) else None

def split_complement(box,cut):
    active=list(box);out=[]
    for k in (0,2,4):
        if active[k]<cut[k]:
            q=active.copy();q[k+1]=cut[k];out.append(tuple(q));active[k]=cut[k]
        if active[k+1]>cut[k+1]:
            q=active.copy();q[k]=cut[k+1];out.append(tuple(q));active[k+1]=cut[k+1]
    return out

def check(ledger,native,allow_open=False):
    version=ledger['version']
    if version not in (1,2):raise ValueError('unsupported proof')
    n=ledger['N'];target=Fraction(*ledger['target']);file=native/f'{n}.txt'
    if hashlib.sha256(file.read_bytes()).hexdigest()!=ledger['native_sha256']:raise ValueError('changed native transcript')
    rect=entries(file);roots=ledger['rectangles']
    if len(roots)!=len(rect):raise ValueError('native rectangle count')
    rules=[]
    for r in ledger['primitive_rules']:
        u=r['parent'];h=r['holes']
        if len(u)!=8 or not u[0]<=n<=u[1] or not good(u[2:]):raise ValueError('rule parent')
        for v in h:
            if len(v)!=8 or not u[0]<=v[0]<=v[1]<=u[1] or not good(v[2:]) or not inside(v[2:],u[2:]):raise ValueError('rule hole')
        if 'record' in r:
            rec=r['record'];rt=rec.get('settings',{}).get('target',[1,1]);rb=rec['band']
            if rec.get('settings',{}).get('algorithm')=='weighted-angular-rational-1':
                from weighted_radial_exact import verified_record
                if not verified_record(rec):raise ValueError('arithmetically incorrect exact certificate')
            if Fraction(*rt)!=target or bool(rec['certified'])!=bool(not rec['pending']):raise ValueError('rule target or status')
            def same(original,canonical):
                if len(original)>=8:return tuple(original[:8])==tuple(canonical)
                return len(original)==4 and tuple(rb)==tuple(canonical[:2]) and tuple(original)==tuple(canonical[2:6]) and canonical[6]<=-target<=target<=canonical[7]
            if not same(rec['root'],u) or len(set(tuple(v) for v in h))!=len(set(tuple(v[:8]) for v in rec['pending'])):raise ValueError('rule identity')
            if any(not any(same(x,y) for y in h) for x in rec['pending']):raise ValueError('rule residual identity')
            if 'partition_cut' in rec:
                part=tuple(rec['partition_cut'])
                if u[0]!=u[1] or not good(part) or not inside(part,u[2:]):
                    raise ValueError('incorrect closed partition intersection')
                pieces={part,*split_complement(tuple(u[2:]),part)}
                if {tuple(v) for v in h}!={(u[0],u[1],*b) for b in pieces}:
                    raise ValueError('incomplete exact partition')
        rules.append((tuple(u[2:]),{tuple(v[2:]) for v in h if v[0]<=n<=v[1]}))
    boxes=[];open_nodes=0
    for ix,(temp,ruleid,children) in enumerate(ledger['nodes']):
        b=tuple(temp)
        if allow_open and ruleid is None and not children and good(b):
            boxes.append(b);open_nodes+=1;continue
        if not good(b) or type(ruleid) is not int or not 0<=ruleid<len(rules) or any(type(k) is not int or not 0<=k<ix for k in children):raise ValueError('invalid proof edge')
        u,h=rules[ruleid];part=overlap(b,u)
        if part is None:raise ValueError('disjoint exclusion')
        required=set(split_complement(b,part))
        required.update(v for q in h if (v:=overlap(part,q)) is not None)
        supplied={boxes[k] for k in children}
        if version==1:
            complete=required==supplied
        else:
            complete=(all(any(inside(v,big) for big in supplied) for v in required)
                      and all(any(inside(v,big) for v in required) for big in supplied))
        if not complete:raise ValueError(('uncovered box boundary',ix))
        boxes.append(b)
    A=Fraction(1667,5000);Y=Fraction(21,20);top=target**2+(n-1)*(target-Fraction(1,2))**2
    for i,((al,ah,yl,yh),j) in enumerate(zip(rect,roots)):
        exact=(max(A,Fraction(al)),Fraction(ah),max(Y,Fraction(yl)),min(top,Fraction(yh)),-target,target)
        if any(exact[k]>exact[k+1] for k in (0,2,4)):continue
        if type(j) is not int or not 0<=j<len(boxes) or not inside(exact,boxes[j]):raise ValueError(('native root not certified',i))
    result=dict(N=n,target=str(target),native_rectangles=len(rect),proof_nodes=len(boxes),primitive_rules=len(rules))
    if allow_open:result['open_nodes']=open_nodes
    return result
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('native',type=Path);p.add_argument('ledgers',type=Path,nargs='+');o=p.parse_args()
    for f in o.ledgers:print(json.dumps(check(json.loads(f.read_text(encoding='utf8')),o.native)),flush=True)
