"""Build the native interval verifiers for a POSIX C++17 compiler and system GMP/MPFR."""
import argparse
import os
from pathlib import Path
import shlex
import subprocess

ROOT=Path(__file__).resolve().parent
JOBS={
    'replaySharp.exe':('baseline/constant.cpp',[]),
    'tag_contact2.dll':('kernel_contact2/tag_contact.cpp',['-DTZ_FAST_FUNCTIONS']),
    'tag_audit.dll':('kernel_audit/tag_contact.cpp',[]),
    'scalarlib.dll':('baseline/scalar_lib.cpp',[]),
    'scalar_fast.dll':('kernel_fast/scalar_fast.cpp',['-DTZ_FAST_FUNCTIONS','-DTZ_FAST_RADIAL_COEFFS']),
    'variance_trace.dll':('kernel_trace/trace_variance.cpp',['-DTZ_FAST_FUNCTIONS']),
    'midtrace.dll':('baseline/midtrace.cpp',[]),
    'angulartrace.dll':('baseline/angulartrace.cpp',[]),
    'peaklib.dll':('baseline/peaklib.cpp',[]),
}
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--cxx',default=os.environ.get('CXX','g++'))
    p.add_argument('--only',choices=list(JOBS),nargs='+');o=p.parse_args()
    for name in o.only or JOBS:
        src,extra=JOBS[name];opts=['-O3','-std=c++17','-ffp-contract=off']
        if os.name!='nt':
            opts+=['-D__declspec(x)=']
            if name.endswith('.dll'):opts+=['-fPIC','-shared']
        elif name.endswith('.dll'):opts+=['-shared']
        command=shlex.split(o.cxx)+opts+extra+[str(ROOT/src),'-lmpfr','-lgmp','-o',str(ROOT/'baseline'/name)]
        subprocess.run(command,check=True)
        print('built',name,flush=True)
if __name__=='__main__':main()
