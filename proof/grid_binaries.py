"""Locate the supplied Windows grid checkers or build the same sources on POSIX."""
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

def prepare_grid_binaries(root):
    if os.name=='nt':
        return root/'upstream_bins'
    source=root/'upstream_checked'/'sources'/'cutoff-91'
    dest=root/'upstream_posix_bins'
    dest.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=dest) as tmp:
        for cpp in sorted(source.glob('*.cpp')):
            target=Path(tmp)/(cpp.stem+'.exe')
            subprocess.run([os.environ.get('CXX','g++'),'-O3','-std=c++17',
                            '-ffp-contract=off',str(cpp),'-o',str(target)],check=True)
            target.replace(dest/target.name)
    return dest
