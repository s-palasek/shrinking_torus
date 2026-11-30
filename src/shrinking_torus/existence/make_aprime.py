"""Construct the approximate inverse A' of the proof from any floating-point approximate inverse A_K.

A' = diag(2^-S_r) Ahat with an int64 matrix Ahat and integers S_r (one per row r).  Any matrix is admissible as an
approximate inverse in Theorem thm:radii (only its injectivity is needed, and it follows from Z0 < 1), so A' is simply
DEFINED by the stored (Ahat, S); floating point is used here only to construct it.  The verification steps read Ahat and S
and never A_K.
Construction: for each row r let 2^(e_r-1) <= max_l |A_K[r,l]| < 2^e_r (frexp) and S_r = BITS - e_r; then
Ahat[r,l] = rint(A_K[r,l] 2^S_r) (ldexp is exact; rint of a binary64 number is exact), so |Ahat| <= 2^BITS.
Default BITS = 60: every entry is a small FLINT fmpz (|x| <= 2^62 - 1).
usage: make_aprime.py AK.npy out_prefix [BITS]
outputs: out_prefix_Ahat.npy (int64, n x n, row-major), out_prefix_S.npy (int64, n), out_prefix_aprime.json"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, time, json
import numpy as np
import exlin as L

T0 = time.time()
ak, outp = sys.argv[1], sys.argv[2]
BITS = int(sys.argv[3]) if len(sys.argv) > 3 else 60
assert BITS <= 61
A = np.load(ak, mmap_mode='r')
n = A.shape[0]; assert A.shape == (n, n) and A.dtype == np.float64
Ah = np.lib.format.open_memmap(outp + '_Ahat.npy', mode='w+', dtype=np.int64, shape=(n, n))
S = np.empty(n, dtype=np.int64)
relerr = []          # non-rigorous diagnostics only
B = 1024
for r0 in range(0, n, B):
    blk = np.asarray(A[r0:r0 + B])
    assert np.all(np.isfinite(blk))
    mx = np.abs(blk).max(axis=1)
    assert np.all(mx > 0)
    _, e = np.frexp(mx)                                   # mx = f 2^e, 0.5 <= f < 1
    s = BITS - e.astype(np.int64)
    sc = np.ldexp(blk, s[:, None].astype(np.int32))         # exact (power-of-two scaling, no overflow: |sc| < 2^BITS)
    q = np.rint(sc)
    assert np.all(np.abs(q) <= 2.0 ** BITS)
    Ah[r0:r0 + B] = q.astype(np.int64)
    S[r0:r0 + B] = s
    relerr.append(float(np.max(np.abs(sc - q))))
    if r0 % (16 * B) == 0:
        print('rows', r0, round(time.time() - T0, 1), flush=True)
Ah.flush(); del Ah
np.save(outp + '_S.npy', S)
# exact re-check of the bound on the stored file
Ah = np.load(outp + '_Ahat.npy', mmap_mode='r')
amax = 0
for r0 in range(0, n, B):
    amax = max(amax, int(np.abs(np.asarray(Ah[r0:r0 + B])).max()))
assert amax <= 1 << BITS
checks = [L.check('Ahat_small_fmpz', 'eq:A', 'max |Ahat| <= 2^%d (int64, small fmpz)' % BITS, str(amax), amax <= 1 << BITS)]
res = dict(readme="Approximate inverse A' = diag(2^-S) Ahat of the existence proof (make_aprime.py), constructed from the "
           "floating-point matrix A_K by row-wise rounding to the grid 2^-S_r. Ahat_file: int64 n x n (.npy, row-major), rows = "
           "unknowns [W-modes, X3-modes, sigma], columns = residual components [W-modes, X3-modes, eta] (order of "
           "rigorous/common.ThetaSet). S_file: int64 vector S_r. A' is the approximate inverse of the proof; A_K is not used "
           "afterwards. max_abs_rounding is a non-rigorous diagnostic (max |A_K 2^S - Ahat| in units of the grid)." + L.PROVENANCE_README,
           n=n, BITS=BITS, S_min=int(S.min()), S_max=int(S.max()), max_abs_Ahat=str(amax),
           max_abs_rounding=max(relerr), checks=checks, seconds=round(time.time() - T0, 1))
res.update(**L.provenance([ak], [outp + '_Ahat.npy', outp + '_S.npy']))
L.dump_json(res, outp + '_aprime.json')
print(json.dumps({k: v for k, v in res.items() if k not in ('readme', 'code_sha256')}, indent=1))
