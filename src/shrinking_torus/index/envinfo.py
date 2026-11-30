"""Software environment and BLAS configuration of the run. usage: envinfo.py out.json"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, platform, json, io, contextlib, numpy, scipy, mpmath, flint
from common_idx import flint_versions          # raises unless FLINT 3.6.0 and python-flint 0.9.0
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    numpy.show_config()
info = dict(readme='Software environment of the Morse-index run (index/envinfo.py); numpy_config is the tail of numpy.show_config(); '
                   'flint_versions: the versions of FLINT and python-flint, required to be exactly 3.6.0 and 0.9.0.',
            python=sys.version, platform=platform.platform(), machine=platform.machine(), numpy=numpy.__version__,
            scipy=scipy.__version__, mpmath=mpmath.__version__, python_flint=flint.__version__, flint_versions=flint_versions(),
            numpy_config=buf.getvalue()[-1500:], cpu=open('/proc/cpuinfo').read().split('model name')[1].split('\n')[0])
json.dump(info, open(sys.argv[1], 'w'), indent=1); print(json.dumps(info, indent=1))
