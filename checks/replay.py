import sys,subprocess,hashlib
from pathlib import Path
if not __debug__: raise RuntimeError("Please enable assertions")
import sympy, mpmath, flint, numpy
print(sys.version.split()[0], 'sympy',sympy.__version__,'mpmath',mpmath.__version__,'python-flint',flint.__version__,'numpy',numpy.__version__)
for f in sorted(Path('.').glob('*.py')): print(hashlib.sha256(f.read_bytes()).hexdigest(),f)
for cmd in ['uniform_local.py','uniform_periodic.py','uniform_zero.py','uniform_weyl.py','polycheck.py','uniform_algebra.py','uniform_kernel.py','audituniform9.py','uniform9_finite.py','check_walks.py 14','check_walks.py 15','check_walks.py 16','check_walks.py 17','uniform_positive.py','uniform_marked.py','uniform_pairing.py 7','exact_probe.py']:
 print('python -X utf8',cmd,flush=True)
 r=subprocess.run([sys.executable,'-X','utf8',*cmd.split()])
 print('Exit',r.returncode,flush=True)
 if r.returncode: sys.exit(r.returncode)
