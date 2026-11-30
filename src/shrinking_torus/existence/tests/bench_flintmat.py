"""Timing of exact FLINT products through flintmat (development benchmark, not part of the proof)."""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, time, os, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import numpy as np
import flintmat as fm
th = int(sys.argv[1]); cfgs = json.loads(sys.argv[2])
fm.set_threads(th)
print('lib', fm.LIBPATH, 'version', fm.flint_version(), 'threads', fm.LIB.flint_get_num_threads(), flush=True)
t = time.time(); print('selftest', fm.selftest(), round(time.time() - t, 2), flush=True)
rng = np.random.default_rng(1)
for n, ab, bb in cfgs:
    a = rng.integers(-(1 << ab), 1 << ab, size=(n, n), dtype=np.int64)
    b = rng.integers(-(1 << bb), 1 << bb, size=(n, n), dtype=np.int64)
    t0 = time.time(); A = fm.from_int64(a); B = fm.from_int64(b); t1 = time.time()
    C = fm.mul(A, B); t2 = time.time()
    q = C.fdiv_rows_to_int64(np.full(n, ab + bb + 14 - 60)); t3 = time.time()
    print(dict(n=n, abits=ab, bbits=bb, copy_in=round(t1 - t0, 2), mul=round(t2 - t1, 2), fdiv_out=round(t3 - t2, 2), cbits=C.max_bits()), flush=True)
    A.free(); B.free(); C.free()
