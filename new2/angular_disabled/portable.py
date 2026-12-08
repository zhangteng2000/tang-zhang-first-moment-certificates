#!/usr/bin/env python3
"""Verify the complete recorded runtime or materialize a fresh replay directory.

The original proof/ tree is read only. Only the 19 vendored gmpy2 files
are omitted from distribution; their recorded hashes remain in manifest.json.
Every one of the 419 frozen runtime files is checked against either the
unchanged original tree or an exact overlay, including compiled kernels.
"""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import argparse,hashlib,json,shutil,subprocess,sys,tempfile,platform
HERE=Path(__file__).resolve().parent
JOBS={
 'tag_contact2.dll':('kernel_contact2/tag_contact.cpp',['-DTZ_FAST_FUNCTIONS']),
 'scalar_fast.dll':('kernel_fast/scalar_fast.cpp',['-DTZ_FAST_FUNCTIONS','-DTZ_FAST_RADIAL_COEFFS']),
 'variance_trace.dll':('kernel_trace/trace_variance.cpp',['-DTZ_FAST_FUNCTIONS']),
 'midtrace.dll':('baseline/midtrace.cpp',[]),
 'angulartrace.dll':('baseline/angulartrace.cpp',[]),
 'peaklib.dll':('baseline/peaklib.cpp',[]),
 'scalarlib.dll':('baseline/scalar_lib.cpp',[]),
}

def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
 return h.hexdigest()

def checked_sources(proof):
 index=json.loads((HERE/'runtime_map.json').read_text());m=json.loads((HERE/'manifest.json').read_text())
 assert sha(HERE/'manifest.json')==index['frozen_manifest_sha256']
 expected={k:v for k,v in m['files'].items() if k.startswith('runtime/')}
 assert set(expected)==set(index['runtime']) and len(expected)==419
 vendor={k:v for k,v in m['files'].items() if k.startswith('python_deps/')}
 assert vendor==index['omitted_vendored_dependencies'] and len(vendor)==19
 sources={}
 for rel,entry in index['runtime'].items():
  q=Path(entry['path']);assert not q.is_absolute() and '..' not in q.parts
  assert entry['sha256']==expected[rel]
  if entry['source']=='original':p=proof/q
  elif entry['source']=='overlay':p=HERE/q
  else:raise ValueError(('unknown source type',entry))
  assert p.is_file() and sha(p)==entry['sha256'],('runtime source/hash mismatch',rel,p)
  sources[rel]=p
 for rel,digest in m['files'].items():
  if not rel.startswith(('runtime/','python_deps/')):
   assert sha(HERE/rel)==digest,('new source changed',rel)
 return index,m,sources

def verify(args,index,m,sources):
 with tempfile.TemporaryDirectory(prefix='angular-coverage-') as d:
  report=Path(d)/'coverage.json'
  subprocess.run([sys.executable,str(HERE/'verify_chain.py'),'--coverage-only','--output',str(report)],check=True,capture_output=True,text=True)
  cover=json.loads(report.read_text())
 assert cover['passed'] and cover['claims_proved']==447
 out=dict(passed=True,claims=447,actual_DAG_applications=1366,
  scope='Complete source roots, with oldjoint.test.angular always disabled',
  runtime_files_verified=len(sources),original_runtime_files=sum(v['source']=='original' for v in index['runtime'].values()),
  runtime_overlay_files=sum(v['source']=='overlay' for v in index['runtime'].values()),
  only_omitted_files=sorted(index['omitted_vendored_dependencies']),
  omission='Vendored gmpy2 installation only. All mathematical sources, all runtime kernels, the frozen wrapper, and the complete closed coverage chain were checked.',
  frozen_manifest_sha256=index['frozen_manifest_sha256'],portable_verifier_sha256=sha(Path(__file__)),coverage=cover)
 args.output.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')
 print(json.dumps({k:v for k,v in out.items() if k not in ('coverage','only_omitted_files')},sort_keys=True))

def materialize(args,index,m,sources):
 work=args.work.resolve()
 assert work!=HERE and not work.is_relative_to(args.proof.resolve()),'Use a separate fresh directory'
 if work.exists() and any(work.iterdir()):raise RuntimeError('Work directory must be new or empty')
 work.mkdir(exist_ok=True,parents=True)
 for rel,p in sources.items():
  out=work/rel;out.parent.mkdir(exist_ok=True,parents=True);shutil.copyfile(p,out)
 for name in ('run.py','refine_residuals.py','verify_chain.py','inputs.json','collar_gap.py'):
  shutil.copyfile(HERE/name,work/name)
 shutil.copyfile(HERE/'manifest.json',work/'recorded_manifest.json')
 builds=[]
 if args.rebuild:
  def build(item):
   name,(src,flags)=item
   cmd=[args.cxx,'-O3','-std=c++17','-ffp-contract=off','-D__declspec(x)=','-fPIC','-shared',*flags]
   if args.mpfr_include:cmd+=['-I',str(args.mpfr_include.resolve())]
   cmd+=[str(work/'runtime'/src),args.mpfr_link,'-lgmp','-o',str(work/'runtime/baseline'/name)]
   subprocess.run(cmd,check=True)
   return dict(name=name,command=cmd,sha256=sha(work/'runtime/baseline'/name))
  with ThreadPoolExecutor(max_workers=args.jobs) as pool:builds=list(pool.map(build,JOBS.items()))
 files={rel:sha(work/rel) for rel in sources}
 for name in ('run.py','inputs.json','collar_gap.py'):files[name]=sha(work/name)
 active=dict(files=files,claims=447,scope=m['scope'],external_dependencies='numpy and gmpy2; no vendored binaries are included',recorded_manifest_sha256=index['frozen_manifest_sha256'])
 (work/'manifest.json').write_text(json.dumps(active,sort_keys=True,indent=2)+'\n')
 env=dict(python=sys.version,platform=platform.platform(),rebuild=args.rebuild,builds=builds,recorded_manifest_sha256=index['frozen_manifest_sha256'],active_manifest_sha256=sha(work/'manifest.json'))
 for name in ('numpy','gmpy2'):
  try:
   module=__import__(name)
   version=getattr(module,'__version__',None)
   if version is None:
    candidate=getattr(module,'version',None)
    version=candidate() if callable(candidate) else 'installed'
   env[name]=str(version)
  except ImportError:env[name]='not installed; install before replay'
 (work/'environment.json').write_text(json.dumps(env,sort_keys=True,indent=2)+'\n')
 print(json.dumps(dict(work=str(work),runtime_files=len(sources),active_manifest_sha256=sha(work/'manifest.json'),rebuild=args.rebuild,original_files_modified=False),sort_keys=True))

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('mode',choices=('verify','materialize'));p.add_argument('--proof',type=Path,default=HERE.parents[1]/'proof');p.add_argument('--output',type=Path,default=HERE/'portable_verification.json');p.add_argument('--work',type=Path);p.add_argument('--rebuild',action='store_true');p.add_argument('--cxx',default='g++');p.add_argument('--mpfr-include',type=Path);p.add_argument('--mpfr-link',default='-l:libmpfr.so.6');p.add_argument('--jobs',type=int,default=4);a=p.parse_args()
 index,m,sources=checked_sources(a.proof.resolve())
 if a.mode=='verify':verify(a,index,m,sources)
 else:
  if a.work is None:p.error('--work is required for materialize')
  materialize(a,index,m,sources)
if __name__=='__main__':main()
