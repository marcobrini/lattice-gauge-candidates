"""Conservative replay of the audited ym1925 interval-insertion certificate.
Adds 1e-10 to every elementwise input uncertainty of every inertia test.
Uses fixed delta=0.0003. This is a sensitivity/robustness check, not an
independent interval engine. All changes are explicit; original untouched.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import sys, importlib.util
from pathlib import Path
spec=importlib.util.spec_from_file_location('audited_cert',Path('scripts/ym1925/cert.py'))
c=importlib.util.module_from_spec(spec); spec.loader.exec_module(c)
old=c.inertia_check
c.inertia_check=lambda M,E:old(M,E+1e-10)
sys.argv=sys.argv[:3]+['0.0003']
c.main()
