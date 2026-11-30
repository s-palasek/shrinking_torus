"""Exact integer matrix products with FLINT (fmpz_mat_mul), called through ctypes on the libflint shipped with python-flint.

Library module (no paths, no I/O).  Every result is an exact integer computation; floating point is not used.

Data movement.  FLINT stores an fmpz with |x| <= COEFF_MAX = 2^62 - 1 inline as a signed 64-bit word (a "small" fmpz);
larger values are tagged pointers to GMP integers.  Hence a C-contiguous int64 numpy block whose entries satisfy
|x| <= 2^62 - 1 is, bit for bit, an array of small fmpz.  We
  * allocate matrices with fmpz_mat_init (FLINT owns the memory),
  * verify at run time that the entries of an r x c matrix are contiguous in row-major order (via the exported function
    fmpz_mat_entry), and
  * copy int64 data in with memmove after checking |x| <= 2^62 - 1, so that every copied word is a valid small fmpz.
Larger entries are set one by one with fmpz_set_str (decimal string of the Python int).
To read a result back we first divide each row exactly by 2^k with floor rounding (_fmpz_vec_scalar_fdiv_q_2exp), then
check with _fmpz_vec_max_bits that every entry has at most 61 bits (so every entry is a small fmpz), and copy the words
out.  Entries that are read back verbatim (k = 0) are subject to the same check.
The module self-test (selftest()) compares products against Python integer arithmetic.

Robustness.  The exact versions FLINT 3.6.0 and python-flint 0.9.0 are required: at import, the version string of the
loaded libflint and the versions reported by python-flint are compared with REQUIRED_FLINT, REQUIRED_PYTHON_FLINT, and a
mismatch raises RuntimeError (FLINT_VERSIONS records them for the step outputs).  The guards that protect the copies
(the bounds |x| <= 2^62 - 1 and 61 bits, the layout checks, the Freivalds test) raise RuntimeError explicitly, and the
module refuses to run under python -O.  After every product
the address of entry (0, 0) is compared with the cached base pointer and the row-major layout is re-checked, and the same
is done before every copy out of a matrix.  Every product with all three dimensions larger than 2 is also checked by an
exact Freivalds test, C x = A (B x), for a pseudo-random integer vector x; the matrix-vector products are separate FLINT
calls with a single column, so that FLINT does not use the algorithm of the large products for them.
"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import ctypes, ctypes.util, glob, os
import numpy as np

COEFF_MAX = (1 << 62) - 1
REQUIRED_FLINT, REQUIRED_PYTHON_FLINT = '3.6.0', '0.9.0'
SLONG = ctypes.c_long
if ctypes.sizeof(SLONG) != 8:
    raise RuntimeError('64-bit C long required')


def _load():
    import flint
    d = os.path.dirname(os.path.dirname(os.path.abspath(flint.__file__)))
    cands = sorted(glob.glob(os.path.join(d, 'python_flint.libs', 'libflint*.so*')))
    if not cands:
        cands = [ctypes.util.find_library('flint')]
    lib = ctypes.CDLL(cands[0])
    P = ctypes.c_void_p
    lib.fmpz_mat_init.argtypes = [P, SLONG, SLONG]; lib.fmpz_mat_init.restype = None
    lib.fmpz_mat_clear.argtypes = [P]; lib.fmpz_mat_clear.restype = None
    lib.fmpz_mat_mul.argtypes = [P, P, P]; lib.fmpz_mat_mul.restype = None
    lib.fmpz_mat_add.argtypes = [P, P, P]; lib.fmpz_mat_add.restype = None
    lib.fmpz_mat_entry.argtypes = [P, SLONG, SLONG]; lib.fmpz_mat_entry.restype = P
    lib.fmpz_mat_max_bits.argtypes = [P]; lib.fmpz_mat_max_bits.restype = SLONG
    lib.fmpz_mat_equal.argtypes = [P, P]; lib.fmpz_mat_equal.restype = ctypes.c_int
    lib.fmpz_set_str.argtypes = [P, ctypes.c_char_p, ctypes.c_int]; lib.fmpz_set_str.restype = ctypes.c_int
    lib.fmpz_get_str.argtypes = [ctypes.c_char_p, ctypes.c_int, P]; lib.fmpz_get_str.restype = ctypes.c_void_p
    lib.fmpz_bits.argtypes = [P]; lib.fmpz_bits.restype = ctypes.c_ulong
    lib._fmpz_vec_scalar_fdiv_q_2exp.argtypes = [P, P, SLONG, ctypes.c_ulong]
    lib._fmpz_vec_scalar_fdiv_q_2exp.restype = None
    lib._fmpz_vec_max_bits.argtypes = [P, SLONG]; lib._fmpz_vec_max_bits.restype = SLONG
    lib.flint_set_num_threads.argtypes = [ctypes.c_int]; lib.flint_set_num_threads.restype = None
    lib.flint_get_num_threads.argtypes = []; lib.flint_get_num_threads.restype = ctypes.c_int
    lib.flint_free = getattr(lib, 'flint_free')
    lib.flint_free.argtypes = [ctypes.c_void_p]; lib.flint_free.restype = None
    lib.fmpz_clear = getattr(lib, 'fmpz_clear')
    lib.fmpz_clear.argtypes = [P]; lib.fmpz_clear.restype = None
    lib.fmpz_sub = getattr(lib, 'fmpz_sub')
    lib.fmpz_sub.argtypes = [P, P, P]; lib.fmpz_sub.restype = None
    return lib, cands[0]


LIB, LIBPATH = _load()


def _check_representation():
    """run-time check of the small-fmpz representation used by the memmove copies: values set by FLINT itself
    (fmpz_set_str) for |x| <= COEFF_MAX are stored as the plain int64 word x, and a word copied in is read back by FLINT
    (fmpz_get_str) as that value.  Also requires exactly FLINT REQUIRED_FLINT (the version string of the loaded library and
    flint.__FLINT_VERSION__) and python-flint REQUIRED_PYTHON_FLINT; raises RuntimeError otherwise.  Returns the versions."""
    import flint
    v = dict(flint=flint_version(), python_flint=str(flint.__version__), python_flint_FLINT=str(flint.__FLINT_VERSION__))
    if v != dict(flint=REQUIRED_FLINT, python_flint=REQUIRED_PYTHON_FLINT, python_flint_FLINT=REQUIRED_FLINT):
        raise RuntimeError('FLINT %s and python-flint %s are required, found %r' % (REQUIRED_FLINT, REQUIRED_PYTHON_FLINT, v))
    M = Mat(1, 4)
    vals = [COEFF_MAX, -COEFF_MAX, 12345, -1]
    for j, x in enumerate(vals):
        M.set_big(0, j, x)
    raw = np.empty(4, dtype=np.int64); ctypes.memmove(raw.ctypes.data, M.base, 32)
    if raw.tolist() != vals:
        raise RuntimeError('small fmpz are not stored as plain int64 words')
    M.set_int64(np.array([[3, -(1 << 61), (1 << 62) - 1, -5]], dtype=np.int64))
    if [M.get_int(0, j) for j in range(4)] != [3, -(1 << 61), (1 << 62) - 1, -5]:
        raise RuntimeError('int64 words copied into an fmpz_mat are not read back as their values')
    M.free()
    return dict(flint=v['flint'], python_flint=v['python_flint'])


def set_threads(k):
    LIB.flint_set_num_threads(int(k))


def flint_version():
    # flint_version is a char array in FLINT 3 (reading it as a char* pointer would crash)
    return (ctypes.c_char * 16).in_dll(LIB, 'flint_version').value.decode(errors='replace')


class Mat:
    """An r x c fmpz_mat owned by FLINT."""
    def __init__(self, r, c):
        self.r, self.c = int(r), int(c)
        self._buf = ctypes.create_string_buffer(128)      # fmpz_mat_struct (<= 32 bytes in FLINT 3)
        self.ptr = ctypes.cast(self._buf, ctypes.c_void_p)
        LIB.fmpz_mat_init(self.ptr, self.r, self.c)
        self._alive = True
        if self.r and self.c:
            self.base = LIB.fmpz_mat_entry(self.ptr, 0, 0)
            self.check_layout()

    def check_layout(self):
        """the entries are at base + 8 (i c + j) (row-major, stride c), with base the cached pointer of entry (0, 0)."""
        if self.r and self.c:
            if LIB.fmpz_mat_entry(self.ptr, 0, 0) != self.base:
                raise RuntimeError('fmpz_mat entries moved')
            for (i, j) in [(0, self.c - 1), (self.r - 1, 0), (self.r - 1, self.c - 1), (self.r // 2, self.c // 3)]:
                if LIB.fmpz_mat_entry(self.ptr, i, j) != self.base + 8 * (i * self.c + j):
                    raise RuntimeError('fmpz_mat entries are not contiguous in row-major order')

    def free(self):
        if self._alive:
            LIB.fmpz_mat_clear(self.ptr); self._alive = False

    def __del__(self):
        try:
            self.free()
        except Exception:
            pass

    def rowptr(self, i):
        return self.base + 8 * i * self.c

    def entry(self, i, j):
        return self.base + 8 * (i * self.c + j)

    def set_int64(self, a, r0=0, c0=0):
        """copy the int64 block a into rows r0.., columns c0.. (entries must be small, i.e. currently small and new
        values |x| <= 2^62-1).  The target entries must not hold big fmpz (they are overwritten without freeing):
        this is guaranteed for freshly initialised matrices and for entries only ever written by this method."""
        a = np.ascontiguousarray(a, dtype=np.int64)
        R, C = a.shape
        if not (0 <= r0 and r0 + R <= self.r and 0 <= c0 and c0 + C <= self.c):
            raise RuntimeError('block does not fit into the matrix')
        self.check_layout()
        if a.size:
            mx = int(np.abs(a).max()) if a.min() > -(1 << 63) else 1 << 63
            if not mx <= COEFF_MAX:
                raise RuntimeError('entry too large for a small fmpz')
        if C == self.c and c0 == 0:
            ctypes.memmove(self.rowptr(r0), a.ctypes.data, a.nbytes)
        else:
            for i in range(R):
                ctypes.memmove(self.entry(r0 + i, c0), a[i].ctypes.data, 8 * C)

    def set_big(self, i, j, v):
        """set entry (i,j) to the Python int v (any size)."""
        if not (0 <= i < self.r and 0 <= j < self.c):
            raise RuntimeError('index out of range')
        if LIB.fmpz_set_str(self.entry(i, j), str(int(v)).encode(), 10) != 0:
            raise RuntimeError('fmpz_set_str failed')

    def get_int(self, i, j):
        p = LIB.fmpz_get_str(None, 10, self.entry(i, j))
        s = ctypes.cast(p, ctypes.c_char_p).value
        LIB.flint_free(p)
        return int(s)

    def max_bits(self):
        return abs(int(LIB.fmpz_mat_max_bits(self.ptr)))

    def fdiv_rows_to_int64(self, shifts, adapt=False):
        """in place: row i -> floor(row i / 2^shifts[i]); then return the rows as an int64 array.
        If adapt, a row whose entries still have more than 61 bits is divided further (floor) by 2^extra_i, and the
        vector extra is returned as well (floor(floor(x/2^a)/2^b) = floor(x/2^(a+b))).  Otherwise such a row raises.
        On return every entry has at most 61 bits (checked; RuntimeError otherwise), hence is a small fmpz and is copied out
        as an int64."""
        shifts = np.asarray(shifts, dtype=np.int64)
        if not (shifts.shape == (self.r,) and shifts.min() >= 0):
            raise RuntimeError('bad shifts')
        out = np.empty((self.r, self.c), dtype=np.int64)
        extra = np.zeros(self.r, dtype=np.int64)
        for i in range(self.r):
            p = self.rowptr(i)
            if shifts[i]:
                LIB._fmpz_vec_scalar_fdiv_q_2exp(p, p, self.c, int(shifts[i]))
            b = abs(int(LIB._fmpz_vec_max_bits(p, self.c)))
            if b > 61 and adapt:
                extra[i] = b - 61
                LIB._fmpz_vec_scalar_fdiv_q_2exp(p, p, self.c, int(extra[i]))
                b = abs(int(LIB._fmpz_vec_max_bits(p, self.c)))
            if not b <= 61:
                raise RuntimeError('row %d has %d > 61 bits' % (i, b))
        self.check_layout()
        ctypes.memmove(out.ctypes.data, self.base, out.nbytes)
        return (out, extra) if adapt else out


def _mul_raw(A, B):
    C = Mat(A.r, B.c)
    LIB.fmpz_mat_mul(C.ptr, A.ptr, B.ptr)
    C.check_layout()
    return C


def freivalds(C, A, B, seed=0):
    """exact test C x == A (B x) for a pseudo-random vector x with entries in [-2^20, 2^20) (matrix-vector products by
    separate FLINT calls with one column).  Returns True or raises."""
    x = np.random.default_rng(seed).integers(-(1 << 20), 1 << 20, size=(B.c, 1), dtype=np.int64)
    X = from_int64(x)
    Bx = _mul_raw(B, X); ABx = _mul_raw(A, Bx); Cx = _mul_raw(C, X)
    ok = LIB.fmpz_mat_equal(Cx.ptr, ABx.ptr) != 0
    for M in (X, Bx, ABx, Cx):
        M.free()
    if not ok:
        raise RuntimeError('Freivalds test of an fmpz_mat product failed')
    return True


def mul(A, B, check=True):
    """exact product C = A B (new Mat).  If all three dimensions exceed 2, the product is also verified by freivalds()."""
    if A.c != B.r:
        raise RuntimeError('dimensions do not match')
    A.check_layout(); B.check_layout()
    C = _mul_raw(A, B)
    if check and min(A.r, A.c, B.c) > 2:
        freivalds(C, A, B)
    return C


def from_int64(a):
    a = np.asarray(a)
    M = Mat(*a.shape); M.set_int64(a); return M


def selftest(seed=0, r=37, k=53, c=29, bits=(61, 58), samples=None):
    """compare FLINT products (through this interface) with Python integer arithmetic; returns True or raises.
    With samples=None every entry is compared; otherwise `samples` pseudo-random entries (plus the corners) are compared,
    which allows production sizes (each Z0 tile runs it with the shape r x k x c = 4096 x 45813 x 4096 of its products).
    Entries are uniform in [-2^bits[0], 2^bits[0]) and [-2^bits[1], 2^bits[1]), and one entry of B is 2^70 + 12345 (a big
    fmpz).  The floor division of the rows by 2^sh_i is tested with shifts large enough for 61-bit quotients."""
    rng = np.random.default_rng(seed)
    a = rng.integers(-(1 << bits[0]), 1 << bits[0], size=(r, k), dtype=np.int64)
    b = rng.integers(-(1 << bits[1]), 1 << bits[1], size=(k, c), dtype=np.int64)
    A = from_int64(a); B = from_int64(b)
    big = (1 << 70) + 12345
    B.set_big(3, 4, big)
    C = mul(A, B)
    if samples is None:
        ij = [(i, j) for i in range(r) for j in range(c)]
    else:
        ij = [(0, 0), (0, c - 1), (r - 1, 0), (r - 1, c - 1), (0, 4), (r - 1, 4)]
        ij += list(zip(rng.integers(0, r, samples).tolist(), rng.integers(0, c, samples).tolist()))
    def bcol(j):
        col = b[:, j].tolist()
        if j == 4:
            col[3] = big
        return col
    ex = {(i, j): sum(x * y for x, y in zip(a[i].tolist(), bcol(j))) for i, j in ij}
    for (i, j), v in ex.items():
        if C.get_int(i, j) != v:
            raise RuntimeError('FLINT self-test: product entry (%d, %d) differs from Python integers' % (i, j))
    sh = np.arange(r) % 7 + max(75, max(k.bit_length() + bits[0] + bits[1], bits[0] + 71) - 59)
    q = C.fdiv_rows_to_int64(sh)
    for (i, j), v in ex.items():
        if int(q[i, j]) != v >> int(sh[i]):     # Python >> is floor division by 2^k
            raise RuntimeError('FLINT self-test: floor division of entry (%d, %d) differs from Python integers' % (i, j))
    A.free(); B.free(); C.free()
    return True


FLINT_VERSIONS = _check_representation()      # dict(flint=REQUIRED_FLINT, python_flint=REQUIRED_PYTHON_FLINT)


if __name__ == '__main__':
    print(LIBPATH, flint_version(), selftest(), selftest(r=1024, k=2048, c=1024, bits=(61, 61), samples=64))
