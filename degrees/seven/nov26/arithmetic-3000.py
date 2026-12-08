from fractions import Fraction
from runpy import run_path
from pathlib import Path
from math import ceil
m=run_path(str(Path(__file__).with_name('arithmetic-2000.py')))
rows=[('.10','.12','1.25','.46','.6','.26'),('.12','.15','1.4','.45','.6','.42'),('.15','.2','1.4','.42','.6','.40'),('.2','.3','1.65','.39','.6','.5'),('.3','.4','1.95','.33','.6','.55'),('.4','.45','2.2','.3','.6','.55'),('.45','.475','2.42','.245','.6','.51'),('.475','.5','2.46','.242','.6','.52')]
for row in rows:
    terms=m['calc'](row,3000,Fraction(1,50),older=True)
    out=[ceil(float(u.b)*10000+1e-9)/10000 for u in terms]
    assert sum(out)<1
    print(row[0],row[1],*out)
