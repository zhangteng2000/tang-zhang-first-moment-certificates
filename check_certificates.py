"""Trace paper estimates to the included inputs, arithmetic records and local tests."""
import argparse
from collections import Counter
import csv
from fractions import Fraction
from hashlib import sha256
from html.parser import HTMLParser
import io
import json
from pathlib import Path
import re
import subprocess
import sys
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parent
PROOF = ROOT / 'proof'
sys.path.insert(0,str(PROOF))
from audit_generation_links import key as claim_key, members
from verify_collars import targets as collar_targets

def require(condition, detail):
    if not condition: raise ValueError(detail)

def text(path):
    return (ROOT/path).read_text(encoding='utf-8-sig')

def labelled_lines(path):
    for line, row in enumerate(text(path).splitlines(),1):
        if row.strip(): yield line, row

def tsv(fields,rows):
    s=io.StringIO()
    out=csv.writer(s,delimiter='\t',lineterminator='\n')
    out.writerow(fields)
    out.writerows(rows)
    return s.getvalue()

def dyadic():
    fields='n bin left right checker ORDER_N depth time_panels angle_panels normalization transcript line nodes leaves'.split()
    output=[]
    for n in range(10,21):
        fd='degrees/finite/' if n<=13 else 'degrees/allrange/nov26/'
        if n<=17:
            file=fd+(f'cert{n}_assert.out' if n<=13 else f'n{n}-certified.out')
            bins=[]
            for no,s in labelled_lines(file):
                a,b,*_=s.split();k=Fraction(a)*32
                require(k.denominator==1,(n,a));k=int(k)
                if n==10: checker='degrees/finite/certified_audit.cpp'; depth,t,d=27,64,12
                elif n==11: checker='degrees/finite/certwater_audit.cpp'; depth,t,d=25,48,8
                elif n==12 or n==13 and k not in (27,28,29):
                    checker='degrees/finite/certconcdual.cpp';depth,t,d=(24,48,8) if n==12 else (25,64,16)
                elif n==13: checker='degrees/finite/certtranslated.cpp';depth,t,d=23,48,8
                elif n<=15:checker='degrees/finite/certtranslated.cpp';depth,t,d=(25,64,16) if n==14 else (27,48,8)
                else:checker='degrees/allrange/nov26/moment_cert.cpp';depth,t,d=27,28,6
                bins.append((k,checker,depth,t,d,'unit disk',file,no,s))
        else:
            folder=f'degrees/n{n}/'
            bins=[]
            for row in csv.DictReader(text(folder+'manifest.tsv').splitlines(),delimiter='\t'):
                file=folder+'transcripts/'+row['source']
                match=[no for no,ss in labelled_lines(file) if ss==row['certificate']]
                require(len(match)==1,(file,row))
                bins.append((int(row['bin']),folder+'sources/'+row['checker'],row['max_depth'],row['T'],row['D'],row['normalization'],file,match[0],row['certificate']))
        start=8 if n<=15 else (7 if n<=18 else 6)
        require(sorted(k for k,*_ in bins)==list(range(start,32)),(n,'dyadic cover'))
        for k,checker,depth,t,d,hyp,file,no,s in sorted(bins):
            m=re.fullmatch(r'(\S+) (\S+) cells (\d+) pass (\d+) fails 0',s)
            require(m and Fraction(m[1])==Fraction(k,32) and Fraction(m[2])==Fraction(k+1,32),(file,no))
            require(int(m[3])==2*int(m[4])-1 and (ROOT/checker).is_file(),(file,no,checker))
            output.append((n,k,m[1],m[2],checker,n-1,depth,t,d,hyp,file,no,m[3],m[4]))
    return tsv(fields,output)

def annulus():
    filebase='degrees/root/nov26/verify/'
    bands=[
        ('1000',1000,3000,6,32,29,['n1000b'],'joint'),
        ('500',500,1000,6,32,31,['n500'],'small'),
        ('250',250,500,6,32,31,['n250','n250retry'],'exact'),
        ('upper300',300,500,32,52,31,['h300','h300r'],'dualc'),
        ('seam300',300,500,51,60,21,['h300x','h925r'],'dualc'),
        ('upper250',250,300,32,58,31,['h250inside','h250r2'],'dualc'),
        ('seam250',250,300,57,60,19,['seam250-complete'],None)]
    witnesses={(w['k'],w['j']):w for w in json.loads(text(filebase+'seam250-witnesses.json'))}
    require(len(witnesses)==57,'57 seam inputs')
    witness_index={key:i for i,key in enumerate(witnesses)}
    ranges={
        '1000':('.00999','.031625','.1','.5'),'500':('.03162','.044722','.1','.5'),
        '250':('.04472','.063246','.1','.5'),'upper300':('.04472','.057736','.5','.8'),
        'seam300':('.04472','.057736','.8','.925'),'upper250':('.05773','.063246','.5','.9'),
        'seam250':('.05773','.063246','.9','.925'),
    }
    output=[]
    for tag,n0,n1,lo,hi,jmax,logs,program in bands:
        won={}
        for name in logs:
            file=filebase+name+'.log'
            lines=text(file).splitlines()
            for i,s in enumerate(lines):
                m=re.fullmatch(r'k=(\d+) j=(\d+) q=0 b=0 nodes=(\d+) leaves=(\d+)/(\d+)/(\d+)/(\d+) open=0',s)
                if not m:continue
                k,j,nodes,*counts=map(int,m.groups())
                if (k,j) in won or not lo<=k<hi or not 0<=j<jmax:continue
                require(i+1<len(lines) and lines[i+1]==f'END {k} {j} 0' and nodes==2*sum(counts)-1,(file,i+1))
                exe=program or witnesses[k,j]['executable']
                require((ROOT/(filebase+exe+'.cpp')).exists(),exe)
                blo,bhi,alo,ahi=ranges[tag]
                require(Fraction(blo)**2*n1<=1<=Fraction(bhi)**2*n0,(tag,'reciprocal square-root range'))
                settings='96/18,192/26,320/30';basis='replay schedule';windex=''
                if program is None:
                    witness=witnesses[k,j];windex=witness_index[k,j];basis='stored witness'
                    require(Fraction(witness['a_hi'])>=Fraction(ahi),(tag,k,j))
                    ahi=witness['a_hi'];settings=f"{witness['panels']}/{witness['depth']}"
                won[k,j]=(tag,n0,n1,k,j,filebase+exe+'.cpp',file,i+1,nodes,sum(counts),blo,bhi,alo,ahi,settings,basis,windex)
        require(len(won)==(hi-lo)*jmax,tag)
        output.extend(won[k] for k in sorted(won))
    return tsv('band N_min N_max k j replay_checker transcript line nodes leaves b_min b_max a_min a_max_argument panels_depth settings_source witness_array_index'.split(),output)

def boundaries():
    _,calls=collar_targets(PROOF)
    recs={}
    for i,s in labelled_lines('review/boundary-new.jsonl'):
        r=json.loads(s)
        require(r['closed'] and (r['source'],r['index']) not in recs,r)
        recs[r['source'],r['index']]=(i,r)
    out=[]
    for src,j,x in calls:
        i,r=recs[src,j]
        require(all(r[k]==x[k] for k in ['N','Y','exponent']),(src,j))
        prog={'collar_map.jsonl':'collar.py','hurwitz_collar_full.jsonl':'hurwitz_radial.py','newton_collar_degree.jsonl':'newton_collar.py'}[src]
        out.append((*x['N'],*x['Y'],x['exponent'],'proof/'+src,j+1,'proof/'+prog,'review/boundary-new.jsonl',i))
    require(len(out)==len(recs)==107,'boundary support count')
    return tsv('N_min N_max Y_min Y_max exponent input input_line checker replay replay_line'.split(),out)

def bridge_tables():
    out=[]
    for name in ('3000','2000','1500','1400','high','high1500','high1400'):
        head='degrees/seven/nov26/'
        code=head+'arithmetic-'+name+'.py';output=head+'checked-'+name+'.out'
        for i,s in labelled_lines(output):out.append((name,i,code,output,s))
    require(len(out)==60,'bridge table size')
    return tsv('table line checker transcript recorded_row'.split(),out)

def rule_rows():
    located={}
    for physical,s in labelled_lines('proof/generation/rows.jsonl'):
        origin,original,row=json.loads(s)
        for part in members(row):
            located.setdefault((origin,claim_key(part)),(physical,original))
    rows=[];distinct=set()
    for N in range(20,80):
        path=PROOF/'geometry_dags'/f'{N}.json'
        dag=json.loads(path.read_bytes())
        raw=PROOF/'slabs_duhamel_1_1_80_3'/f'{N}.txt'
        require(dag['N']==N and sha256(raw.read_bytes()).hexdigest()==dag['native_sha256'],N)
        for j,r in enumerate(dag['primitive_rules']):
            k=r['origin'],claim_key(r['record']);distinct.add(k)
            require(k in located,(N+1,j,k))
            physical,original=located[k]
            rows.append((N+1,j,physical,r['record']['settings']['algorithm']))
    require(len(rows)==89472 and len(distinct)==46551 and len({x[2] for x in rows})==45901,'rule correspondence totals')
    return tsv('n rule transcript_line algorithm'.split(),rows)

def other_jobs():
    jobs=[]
    f='radius/radius-trial.jsonl'
    for i,s in labelled_lines(f):
        x=json.loads(s);lo,hi,n0,n1,step=x['args']
        require('failed=0' in x['output'][0],(f,i))
        jobs.append(('R1',f'N={n0}..{n1}; a=[{lo}/10000,{hi}/10000]; step={step}/10000','radius/finite.cpp',f,i))
    require(len(jobs)==36,'small radius jobs')
    f='variance/intervals.json'
    for i,b in enumerate(json.loads(text(f))['blocks']):
        jobs.append(('V',f"N={b['N']}; leaves={b['leaves']}",'variance/verify.cpp',f,'blocks['+str(i)+']'))
    for tag in ('threshold500','threshold300','threshold250_seam','threshold250'):
        folder='degrees/effective/nov26/'+tag+'/'
        if tag=='threshold500':
            for i,s in labelled_lines(folder+'rechecked.out'):
                jobs.append(('H',s,folder+'certificate.py',folder+'rechecked.out',i))
        else:
            for k in range(11):
                path=folder+('widecert.log' if tag=='threshold300' else 'log'+str(k))
                selected=[(i,s) for i,s in labelled_lines(path) if re.fullmatch(str(k)+r' \d+ \S+',s)]
                require(len(selected)==1,(tag,k))
                j,s=selected[0]; require(Fraction(s.split()[-1])>0,s)
                jobs.append(('H',f'{tag} group {s}',folder+'widecert.py',path,j))
    return tsv('entry parameters checker transcript selector'.split(),jobs)

def grid_jobs():
    files=['upstream_base_replay.jsonl','upstream_fixed_release.jsonl','upstream_grouped_release.jsonl','upstream_high_actual.jsonl']
    out=[]
    for file in files:
        for i,s in labelled_lines('proof/'+file):
            r=json.loads(s)
            if r.get('closed') is False:continue
            cut=r.get('cut',91)
            source=f"proof/upstream_checked/sources/cutoff-{cut}/{r['program']}.cpp"
            require((ROOT/source).is_file() and r['last'].endswith(('open=0','open 0')),(file,i,source))
            out.append((file.split('_')[1],json.dumps(r.get('N',r.get('degree')),separators=(',',':')),r.get('grid','grouped'),json.dumps(r.get('cell',[]),separators=(',',':')),source,'proof/'+file,i))
    return tsv('series degree_parameter grid cell checker transcript line'.split(),out)

def threshold_boxes():
    out=[]
    base='degrees/effective/nov26/'
    def append(tag,group,path,selector,rects,domain,record,line,fn):
        parsed=[tuple(map(Fraction,r)) for r in rects]
        a,b,c,d=map(Fraction,domain)
        require(all(a<=l<h<=b and c<=u<v<=d for l,h,u,v in parsed),(tag,group,'out of domain'))
        xs=sorted({a,b}|{e for row in parsed for e in row[:2]})
        for l,h in zip(xs,xs[1:]):
            pieces=sorted((u,v) for x,y,u,v in parsed if x<=l<h<=y)
            require(pieces and pieces[0][0]==c and pieces[-1][1]==d and all(y==z for (_,y),(z,_) in zip(pieces,pieces[1:])),(tag,group,l))
        for j,r in enumerate(rects):
            out.append((tag,group,base+tag+'/'+path,selector,j,*r,base+tag+'/'+fn,base+tag+'/'+record,line))
    tag='threshold500'
    data=json.loads(text(base+tag+'/cover.json'))
    for i,(group,range_) in enumerate([('high',['.5','1','0','1']),('small',['.5','1','0','1']),('pair',['.25','.9','0','.52'])],1):
        info=text(base+tag+'/rechecked.out').splitlines()[i-1].split()
        require(info[0]==group and int(info[1])==len(data[group]) and Fraction(info[2])>0,info)
        append(tag,group,'cover.json',group,data[group],range_,'rechecked.out',i,'certificate.py')
    for tag in ('threshold300','threshold250_seam','threshold250'):
        a0='.96' if tag=='threshold250' else '.925'
        a1='.96' if tag=='threshold250_seam' else '1'
        lim='.25 .4 .6 .8 .85 .9 .94 .96 .977 .987421'.split()
        for k in range(11):
            if k<9:
                path=f'pwide{k}.json';dom=[lim[k],lim[k+1],'0','.86' if tag=='threshold300' else '1']
            else:path='highwide.json' if k==9 else 'smallwide.json';dom=[a0,a1,'0','1']
            raw=json.loads(text(base+tag+'/'+path))
            record='widecert.log' if tag=='threshold300' else f'log{k}'
            hits=[(i,s) for i,s in labelled_lines(base+tag+'/'+record) if re.fullmatch(str(k)+r' \d+ \S+',s)]
            require(len(hits)==1 and int(hits[0][1].split()[1])==len(raw) and Fraction(hits[0][1].split()[2])>0,(tag,k))
            append(tag,k,path,'array',raw,dom,record,hits[0][0],'widecert.py')
    return tsv('family group input selector row x_low x_high y_low y_high checker transcript line'.split(),out)

def collar_use():
    base,calls=collar_targets(PROOF)
    fresh={(json.loads(s)['source'],json.loads(s)['index']):i for i,s in labelled_lines('review/boundary-new.jsonl')}
    sources={s:[json.loads(t) for _,t in labelled_lines('proof/'+s)] for s,_,_ in calls}
    rows=[]
    for pos,x in enumerate(base,1):
        n=x['N'][0];src=x['source']; left,right=map(Fraction,x['Y'])
        possible=[]
        for j,s in enumerate(sources[src]):
            if not s['N'][0]<=n<=s['N'][1] or s['exponent']>x['exponent']:continue
            if s.get('certified') is not True and not any(flag and k==s['exponent'] for k,flag,_ in s.get('checks',[])):continue
            lo,hi=map(Fraction,s['Y']);possible.append((lo,hi,j))
        while left<right:
            hi,j=max((hi,j) for lo,hi,j in possible if lo<=left<hi)
            rows.append((n+1,pos,left,min(right,hi),'proof/'+src,j+1,'review/boundary-new.jsonl',fresh[src,j]))
            left=hi
    require(len({x[1] for x in rows})==409,'unrepresented collar stratum')
    return tsv('n stratum_line Y_from Y_to input input_line outcome outcome_line'.split(),rows)

def weighted_uses():
    inputs={}
    for i in range(5):
        path=f'review/rational-input-{i}.jsonl'
        for j,s in labelled_lines(path):
            q=json.loads(s);k=tuple(q['root']),q['settings']['panels']
            require(k not in inputs,k);inputs[k]=(path,j,q['rational_certificate'])
    found={};counts=Counter()
    for N in range(20,80):
        graph=json.loads((PROOF/'geometry_dags'/f'{N}.json').read_bytes())
        for j,rule in enumerate(graph['primitive_rules']):
            for r in members(rule['record']):
                if r['settings'].get('algorithm')!='weighted-angular-rational-1' or r.get('rational_certificate',{}).get('reason')!='weighted angular integral':continue
                k=tuple(r['root']),r['settings']['panels']
                require(k in inputs and r['rational_certificate']==inputs[k][2],(N,j,k))
                found.setdefault(k,(N+1,j));counts[k]+=1
    require(len(found)==len(inputs)==2993,'weighted inputs missing a use')
    return tsv('input line n example_rule_number uses'.split(),[(*inputs[k][:2],*found[k],counts[k]) for k in sorted(found,key=lambda k:inputs[k][:2])])

TABLES={'thresholds.tsv':threshold_boxes,'strata.tsv':collar_use,'weighted.tsv':weighted_uses,'dyadic.tsv':dyadic,'middle.tsv':annulus,'boundary.tsv':boundaries,'tables.tsv':bridge_tables,'jobs.tsv':other_jobs,'grid.tsv':grid_jobs,'rules.tsv':rule_rows}

class Page(HTMLParser):
    def __init__(self):
        super().__init__();self.ids=set();self.links=[]
    def handle_starttag(self,tag,attrs):
        a=dict(attrs)
        if 'id' in a:
            require(a['id'] not in self.ids,('duplicate anchor',a['id']))
            self.ids.add(a['id'])
        if 'href' in a:self.links.append(a['href'])

def lookup(name,which):
    with (ROOT/'index'/name).open(encoding='utf8') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            if all(int(r[k])==v for k,v in which.items()):return r
    raise ValueError(('no such entry',which))

def display(args):
    if args.rule is not None:
        n,j=args.rule;r=lookup('rules.tsv',{'n':n,'rule':j})
        entry=json.loads((PROOF/'geometry_dags'/f'{n-1}.json').read_bytes())['primitive_rules'][j]
        flag=int(r['transcript_line'])
        from itertools import islice
        with (PROOF/'generation'/'rows.jsonl').open(encoding='utf8') as f:origin,line,row=json.loads(next(islice(f,flag-1,flag)))
        k=claim_key(entry['record'])
        require(origin==entry['origin'] and any(claim_key(p)==k for p in members(row)),(n,j))
        print(json.dumps(dict(degree=n,rule=j,ledger=f'proof/geometry_dags/{n-1}.json',record=r,transcript='proof/generation/rows.jsonl',source_label=origin,source_line=line,box=entry['record']['root'],settings=entry['record']['settings'],replay=f'python proof/replay.py certificates --degree {n} --index {j} {j} --out rerun'),indent=2))
    else:
        n,k=args.bin;r=lookup('dyadic.tsv',{'n':n,'bin':k})
        print(json.dumps(r,indent=2))
        if n>=18:print(f'python degrees/n{n}/replay.py --run --degree {n} --bin {k}')
        else:print(f'python degrees/replay_bin.py {n} {k}')

def recheck_arithmetic():
    tasks=[
        ('arithmetic/large-tables.tsv','arithmetic/large_tables.py',[]),
        ('arithmetic/drift.tsv','degrees/effective/nov26/threshold300_90/drift.py',[]),
        ('arithmetic/degree7.txt','degrees/finite/degree7.py',[]),
        ('arithmetic/degree8.txt','degrees/finite/low_exact.py',['8']),
        ('arithmetic/degree9.txt','degrees/finite/low_exact.py',['9']),
        ('arithmetic/corners.txt','degrees/allrange/nov26/corners.py',[str(n) for n in range(15,21)]),
    ]
    for record,source,args in tasks:
        result=subprocess.run([sys.executable,'-X','utf8',str(ROOT/source),*args],cwd=ROOT,
                              capture_output=True,encoding='utf8',check=True)
        require(not result.stderr and result.stdout==text(record),('arithmetic mismatch',record,result.stderr))
        print(f'{record} reproduced by {source}.',flush=True)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    group=parser.add_mutually_exclusive_group()
    group.add_argument('--bin',type=int,nargs=2,metavar=('N_POLYNOMIAL','K'))
    group.add_argument('--rule',type=int,nargs=2,metavar=('N_POLYNOMIAL','J'))
    group.add_argument('--tables',action='store_true',help='recompute and compare the six exact arithmetic outputs')
    args=parser.parse_args()
    if args.tables:recheck_arithmetic();return
    if args.bin or args.rule:display(args);return
    for name,make in TABLES.items():
        data=make();require(data==text('index/'+name),('index mismatch',name))
        print(f'{name}: {len(data.splitlines())-1} entries checked.')
if __name__=='__main__':main()
