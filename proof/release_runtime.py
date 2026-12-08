"""Locate the MPFR runtime supplied by a native Windows gmpy2 installation."""
from importlib.util import find_spec
import os
from pathlib import Path
ROOT=Path(__file__).resolve().parent
RUNTIME_DIRS=[]
if os.name=='nt':
    candidates=[ROOT/'proof_deps'/'gmpy2.libs']
    spec=find_spec('gmpy2')
    if spec and spec.origin:candidates.append(Path(spec.origin).resolve().parents[1]/'gmpy2.libs')
    RUNTIME_DIRS=list(dict.fromkeys(p for p in candidates if p.is_dir()))
    if RUNTIME_DIRS:
        os.environ['PATH']=os.pathsep.join(map(str,RUNTIME_DIRS))+os.pathsep+os.environ.get('PATH','')
RUNTIME_COOKIES=[os.add_dll_directory(str(p)) for p in RUNTIME_DIRS]
