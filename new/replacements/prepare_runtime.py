"""Build an isolated POSIX runtime from the unmodified original supplement.

Needs a C++17 compiler, GMP and MPFR, numpy and gmpy2. The MPFR header
shipped with a gmpy2 wheel can be used via --mpfr-include. No original
source or binary is modified. Old Newton and half-plane implementations
are deliberately omitted; replay_rules.py injects their replacement.
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import argparse,hashlib,json,shutil,subprocess

JOBS={
 'tag_contact2.dll':('kernel_contact2/tag_contact.cpp',['-DTZ_FAST_FUNCTIONS']),
 'scalar_fast.dll':('kernel_fast/scalar_fast.cpp',['-DTZ_FAST_FUNCTIONS','-DTZ_FAST_RADIAL_COEFFS']),
 'variance_trace.dll':('kernel_trace/trace_variance.cpp',['-DTZ_FAST_FUNCTIONS']),
 'midtrace.dll':('baseline/midtrace.cpp',[]),
 'angulartrace.dll':('baseline/angulartrace.cpp',[]),
 'peaklib.dll':('baseline/peaklib.cpp',[]),
 'scalarlib.dll':('baseline/scalar_lib.cpp',[]),
}

def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('source',type=Path);p.add_argument('destination',type=Path)
 p.add_argument('--cxx',default='g++');p.add_argument('--mpfr-include',type=Path)
 p.add_argument('--mpfr-link',default='-l:libmpfr.so.6')
 p.add_argument('--jobs',type=int,default=4);o=p.parse_args()
 source=o.source.resolve();dest=o.destination.resolve()
 assert source!=dest and not dest.is_relative_to(source),'Use a separate runtime directory'
 if dest.exists() and any(dest.iterdir()):raise RuntimeError('Destination must be new or empty')
 dest.mkdir(parents=True,exist_ok=True);copied=[]
 def copy(file):
  rel=file.relative_to(source);out=dest/rel;out.parent.mkdir(parents=True,exist_ok=True)
  shutil.copyfile(file,out);copied.append(dict(path=str(rel),sha256=hashlib.sha256(file.read_bytes()).hexdigest()))
 for file in source.glob('*.py'):
  if file.name not in ('newton_collar.py','hurwitz_radial.py'):copy(file)
 for folder in ('baseline','kernel_contact2','kernel_fast','kernel_trace','kernel_audit'):
  for file in (source/folder).rglob('*'):
   if file.is_file() and file.suffix in ('.cpp','.hpp','.h','.c'):copy(file)
 copy(source/'collar_combined2.jsonl')
 for N in range(20,80):copy(source/'slabs_duhamel_1_1_80_3'/f'{N}.txt')
 def compile_one(item):
  name,(src,extra)=item
  cmd=[o.cxx,'-O3','-std=c++17','-ffp-contract=off','-D__declspec(x)=','-fPIC','-shared',*extra]
  if o.mpfr_include:cmd+=['-I',str(o.mpfr_include.resolve())]
  cmd+=[str(dest/src),o.mpfr_link,'-lgmp','-o',str(dest/'baseline'/name)]
  subprocess.run(cmd,check=True)
  print('built '+name,flush=True)
  return dict(name=name,command=cmd,sha256=hashlib.sha256((dest/'baseline'/name).read_bytes()).hexdigest())
 with ThreadPoolExecutor(max_workers=o.jobs) as pool:builds=list(pool.map(compile_one,JOBS.items()))
 (dest/'replacement_runtime_manifest.json').write_text(json.dumps(dict(sources=copied,builds=builds),indent=2)+'\n')
 print(str(dest))

if __name__=='__main__':main()
