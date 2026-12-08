"""Recompute the seven interval tables for the analytic large-degree estimates."""
from pathlib import Path
import subprocess
import sys

BASE=Path(__file__).resolve().parent/'seven'/'nov26'
total=0
for label in ('1400','1500','2000','3000','high','high1400','high1500'):
    result=subprocess.run([sys.executable,str(BASE/('arithmetic-'+label+'.py'))],
                          cwd=BASE,check=True,text=True,capture_output=True)
    table=[line.split() for line in result.stdout.splitlines() if line.strip()]
    expected=[line.split() for line in (BASE/('checked-'+label+'.out')).read_text().splitlines() if line.strip()]
    if result.stderr or not table or table!=expected:
        raise ValueError(('different interval table',label))
    total+=len(table)
    print(label,len(table))
if total!=60: raise ValueError('unaccounted rows')
print('60 rows in seven tables')
