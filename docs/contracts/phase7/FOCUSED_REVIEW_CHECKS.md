> **Historical review material only.** These instructions are superseded. See the [approved amendment](NOTEBOOK_701_BY_DECISION_CERTIFIED_V1.md).

# Focused Phase 7 review checks

Run from the isolated phase7-certified worktree. The shared interpreter
loads this checkout's src. No external reference root was selected.
The commands below omit redundant shell setup between processes. Record
$LASTEXITCODE immediately after each invocation.

```powershell
$env:PYTHONPATH="$PWD/src"; $env:PYTHONDONTWRITEBYTECODE="1"; $py="$HOME/OneDrive/Documentos/Proyectos/pancancer-epigenetics/.venv/Scripts/python.exe";
& $py -m pytest -q -p no:cacheprovider --tb=short tests/test_phase7_certified.py tests/test_phase7_reference_prefix.py
# 5 passed, 1 skipped (external prefix), exit 0
& $py -m pytest -q -p no:cacheprovider --tb=short tests/test_notebook_702_703_execution.py::test_certified_publication_through_703 --show-capture=no
# Initial test development, exit 1. CSV int64 versus native int32.
# Check exact values across CSV and strict keyed equality within 702.
& $py -m pytest -q -p no:cacheprovider --tb=short tests/test_notebook_702_703_execution.py::test_certified_publication_through_703 --show-capture=no tests/test_execution_runner.py -k 'certified or authoritative_production_plan or 701_approvals'
# 6 passed, 32 deselected, exit 0
& $py -m pytest -q -p no:cacheprovider --tb=short tests/test_notebook_701_execution.py --show-capture=no
# 22 passed, exit 0
& $py -m pytest -q -p no:cacheprovider --tb=short tests/test_notebook_702_703_execution.py::test_certified_publication_through_703 --show-capture=no tests/test_phase7_certified.py tests/test_execution_runner.py::test_certified_amendment_invalidates_preparation
# Final assertions, 9 passed, exit 0. Groups overlap.
```

## Windows diagnostic subprocesses

The downstream group passed all 14 tests and exited 0. The fresh-kernel
test passed, returned pytest status 0, reached the registered exit callback,
then exited 3221225480 (0xC0000008). Its diagnostic parent returned 1 by
design. No failed setup, call or teardown report was emitted. The two
invocations used this harness with the indicated argument lists.

```powershell
@'
import atexit, subprocess, sys
probe = """
import atexit, sys
atexit.register(print, 'early registered atexit callback', flush=True)
import pytest
class Trace:
    def pytest_runtest_logreport(self, report):
        if report.failed: print(report.when, report.nodeid, flush=True)
    def pytest_sessionfinish(self, session, exitstatus):
        print('sessionfinish', int(exitstatus), flush=True)
rc = pytest.main(['-q','-p','no:cacheprovider','--tb=short','--show-capture=no', *sys.argv[1:]], plugins=[Trace()])
print('pytest.main returned', int(rc), flush=True)
sys.exit(rc)
"""
for args in [['-c','import numpy, pandas, h5py, pyarrow, scipy, pytest; print("imports OK")'], ['-c',probe,'tests/test_notebook_702_703_execution.py']]:
    rc = subprocess.run([sys.executable, '-u', *args]).returncode
    print(args[-1], rc, hex(rc & 0xffffffff), flush=True)
    if rc: sys.exit(1)
'@ | & $py -
# For the second invocation replace the "for args" line with
# for args in [['-c',probe,'tests/test_execution_runner.py::test_nbclient_fresh_kernels_first_run_and_review']]:
```

The import controls exited 0. Both a Jupyter kernel lifecycle alone and
a trivial notebook reached body completion and the callback before the
parent observed 0xC0000008 for each child. Both diagnostic wrappers below
return 0 after printing child codes. The isolated graceful shutdown used
Python 3.11.8, jupyter_client 8.9.1, ipykernel 7.3.0, pyzmq 27.1.0 and
nbclient 0.11.0. It reproduced the same code with a temporary profile.
These are environment reproductions independent of project code. The
specific native component and cause of the earlier suite exit remain unknown.

```powershell
$env:PYTHONPATH=''
@'
import sys,subprocess
base = """import atexit
atexit.register(print,'atexit',flush=True)
import nbformat, nbclient, sys
from jupyter_client import KernelManager
"""
for label,body in [
('imports',''),
('kernel',"""km=KernelManager(kernel_name='python3')
km.kernel_spec.argv[0]=sys.executable
km.start_kernel()
km.shutdown_kernel(now=True)
"""),
('nbclient',"""nb=nbformat.v4.new_notebook(cells=[nbformat.v4.new_code_cell('1+1')])
client=nbclient.NotebookClient(nb,kernel_name='python3',timeout=30)
client.create_kernel_manager()
client.km.kernel_spec.argv[0]=sys.executable
client.execute()
assert nb.cells[0].outputs[0].data['text/plain']=='2'
""")]:
    rc=subprocess.run([sys.executable,'-u','-c',base+body+"\nprint('body complete')"]).returncode
    print(label,rc,hex(rc & 0xffffffff),flush=True)
'@ | & $py -
$env:PYTHONPATH="$PWD/src"; $env:PYTHONDONTWRITEBYTECODE="1"; $py="$HOME/OneDrive/Documentos/Proyectos/pancancer-epigenetics/.venv/Scripts/python.exe";
@'
import sys, subprocess, tempfile, os
from importlib.metadata import version
print(sys.version,[(p,version(p)) for p in ('jupyter_client','ipykernel','pyzmq','nbclient')])
with tempfile.TemporaryDirectory() as d:
    env=dict(os.environ, IPYTHONDIR=d, JUPYTER_RUNTIME_DIR=d, JUPYTER_CONFIG_DIR=d)
    body="""import atexit, sys
atexit.register(print,'atexit',flush=True)
from jupyter_client import KernelManager
km=KernelManager(kernel_name='python3')
km.kernel_spec.argv[0]=sys.executable
km.start_kernel()
km.shutdown_kernel(now=False)
print('graceful shutdown returned')
"""
    rc=subprocess.run([sys.executable,'-I','-u','-c',body],env=env,cwd=d).returncode
    print(rc,hex(rc & 0xffffffff))
'@ | & $py -
```
