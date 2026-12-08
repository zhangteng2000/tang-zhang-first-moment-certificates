from pathlib import Path
import json,sys
w=Path(__file__).resolve().parent
sys.path.insert(0,str(w))
from audit import I,loadfn
from certificate import cover
import high as stock
# Import our explicitly chosen source rather than any same-named historical module.
import importlib.util
sp=importlib.util.spec_from_file_location('domain_high',w/'high.py');h=importlib.util.module_from_spec(sp);sp.loader.exec_module(h)
p=w/'high.json'
if not p.is_file():
 rows=[];h.boxes(.9,1,0,1,0,rows)
 p.write_text(json.dumps([[str(t) for t in row[:4]] for row in rows]))
rows=json.loads(p.read_text());cover(rows,['.9','1','0','1'])
f=loadfn(w/'high.py',['upper'])['upper'];r=[]
for row in rows:r.append(float((1-f(*map(I,row)))))
assert min(r)>.001
print('certified',len(rows),'margin',min(r))
