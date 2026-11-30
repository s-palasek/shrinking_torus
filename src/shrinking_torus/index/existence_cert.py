"""Adapter: the constants of the existence certificate that the index chain (s3_eps.py) needs.

load(cert_dir, fmt) returns a dict of exact Fractions (bounds in the stated direction) and the list of files read:
  ubar_sha256   sha256 of the approximate zero Ubar the certificate is about (checked against the Ubar used here)
  ubar_path     path of a copy of Ubar inside cert_dir, if there is one (else None)
  r             upper bound of the verified radius r_min (the zero U_* lies within r of Ubar in the norm of the paper)
  tau           upper bound with tau^2 sigma_bar >= 1 (checked in s3)
  vartheta      the weight of the sigma-component in the norm (exact, or a lower bound): |sigma_* - sigma_bar| <= r/vartheta
  b0, b1, b2, btt  upper bounds of |Xbar|_1, |Xbar_x|_1, |Xbar_t|_1, |Xbar_tt|_1  (None if absent: s3 uses its own exact values)
  M0, M1, M2    upper bounds of ||M_0||, ||M_1||, ||M_2||  (Lemma lem:second / Table tab:bounds)
  sqrt_sigma    upper bound of sigma_bar^(1/2) if stated (checked by squaring in s3; s3 uses its own exact bound)
  verified      True iff the certificate states that the radii-polynomial test passed and no part of it is provisional
  files         the JSON files whose content was read (their sha256 is recorded by s3)
  manifest      ('exact' only) path of the MANIFEST.json of the existence certificate (its sha256 is recorded by s3 and s6)

Formats:
  'exact'  the float-free existence certificate (package `existence`).  The key names are pinned (EXACT_KEYS below) and a
           missing key is an error.  A quantity read from several files must have the same value in all of them.  Accepted
           values: a decimal or 'p/q' string (exact rational), or a binary64 hex string for keys ending in _hex.  A JSON
           float is refused.  Every key whose name ends in 'provisional' in a file read must be the boolean False, and the
           keys listed in PROVISIONAL_KEYS must be present.  Every file read must match its sha256 in the MANIFEST.json of
           the certificate directory.
  'planA'  the certificate of the earlier floating-point pipeline (not part of this package): step2_exact.json,
           step3_linear.json, step5_radii_certificate.json.
  'auto'   'planA' if step5_radii_certificate.json exists, else 'exact'.
"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import os, json, glob
from fractions import Fraction as Fr
from common_idx import sha256_file


def _fr(v):
    if isinstance(v, (list, tuple)):
        raise TypeError
    if isinstance(v, bool):
        raise TypeError
    if isinstance(v, int):
        return Fr(v)
    if isinstance(v, float):
        raise TypeError('float value in certificate: refuse (decimal string, rational or hex required)')
    s = str(v).strip()
    if s.lower().startswith(('0x', '-0x')):
        return Fr(float.fromhex(s))
    return Fr(s)


def load_planA(cdir):
    f2, f3, f5 = (os.path.join(cdir, f) for f in ('step2_exact.json', 'step3_linear.json', 'step5_radii_certificate.json'))
    c2, c3, c5 = json.load(open(f2)), json.load(open(f3)), json.load(open(f5))
    if not (c2['ubar_sha256'] == c3['ubar_sha256'] == c5['ubar_sha256']):
        raise RuntimeError("check failed: c2['ubar_sha256'] == c3['ubar_sha256'] == c5['ubar_sha256']")
    vth = Fr(float.fromhex(c3['vartheta_hex']))
    if not (abs(Fr(c5['vartheta']) - vth) < Fr(1, 10 ** 12)):
        raise RuntimeError("check failed: abs(Fr(c5['vartheta']) - vth) < Fr(1, 10 ** 12)")
    ub = os.path.join(cdir, 'ubar_T250.json')
    return dict(fmt='planA', ubar_sha256=c5['ubar_sha256'], ubar_path=(ub if os.path.exists(ub) else None),
                r=Fr(c5['r_min']), tau=Fr(c5['tau']), vartheta=vth,
                b0=Fr(c2['b0']), b1=Fr(c2['b1']), b2=Fr(c2['b2']), btt=Fr(c2['btt']),
                M0=Fr(c2['M_norm']['0']), M1=Fr(c2['M_norm']['1']), M2=Fr(c2['M_norm']['2']),
                sqrt_sigma=Fr(c5['sqrt_sigma']),
                verified=bool(c5['verified'] is True and c5['Z0_plus_Z1_lt_1'] is True),
                files=[f2, f3, f5],
                source_keys=dict(r='step5:r_min', tau='step5:tau', vartheta='step3:vartheta_hex', b='step2:b0,b1,b2,btt',
                                 M='step2:M_norm', verified='step5:verified and Z0_plus_Z1_lt_1'))


# Pinned key names of the 'exact' format: quantity -> list of (file, dotted key); a dotted name a.b is key b of the dict at a.
EXACT_KEYS = dict(
    ubar_sha256=[('ex_radii.json', 'ubar_sha256')],
    r=[('ex_radii.json', 'r_min')],
    tau=[('ex_radii.json', 'tau')],
    vartheta=[('ex_alpha.json', 'vartheta_hex'), ('ex_radii.json', 'vartheta_hex')],
    b0=[('ex_radii.json', 'b0'), ('ex_s2.json', 'b0')],
    b1=[('ex_radii.json', 'b1'), ('ex_s2.json', 'b1')],
    b2=[('ex_radii.json', 'b2'), ('ex_s2.json', 'b2')],
    M0=[('z1prep_prep.json', 'M_norm.0')], M1=[('z1prep_prep.json', 'M_norm.1')], M2=[('z1prep_prep.json', 'M_norm.2')],
    sqrt_sigma=[('ex_radii.json', 'sqrt_sigma')],
)
# btt is not stated by the 'exact' certificate; s3 then uses the exact value of s2 (btt = None).
VERIFIED_KEYS = [('ex_radii.json', 'Z0_plus_Z1_lt_1'), ('ex_radii.json', 'verified')]     # must be the boolean True
PROVISIONAL_KEYS = [('ex_radii.json', 'Z1_provisional'), ('z1_z1.json', 'provisional')]  # must be present and False
# files read for their flags only (checked against the MANIFEST and recorded, no quantity is taken from them)
FLAG_FILES = ['ex_z0.json', 'z1_z1.json']


def _get(d, name):
    cur = d
    for part in name.split('.'):
        if not isinstance(cur, dict) or part not in cur:
            raise KeyError(name)
        cur = cur[part]
    return cur


def _walk(d, prefix=''):
    """yield (dotted key, value) for every key of nested dicts and of dicts inside lists."""
    if isinstance(d, dict):
        for k, v in d.items():
            yield (prefix + str(k), v)
            yield from _walk(v, prefix + str(k) + '.')
    elif isinstance(d, list):
        for i, v in enumerate(d):
            yield from _walk(v, prefix + str(i) + '.')


def _fail(msg):
    raise RuntimeError('existence certificate (format exact): ' + msg)


def load_exact(cdir):
    man_path = os.path.join(cdir, 'MANIFEST.json')
    if not os.path.isfile(man_path):
        _fail(f'MANIFEST.json not found in {cdir}')
    man = json.load(open(man_path))
    if not isinstance(man.get('certificates'), dict):
        _fail('MANIFEST.json has no dict "certificates"')
    names = sorted({f for L in EXACT_KEYS.values() for f, _ in L} | {f for f, _ in VERIFIED_KEYS}
                   | {f for f, _ in PROVISIONAL_KEYS} | set(FLAG_FILES))
    J = {}
    for nm in names:
        p = os.path.join(cdir, nm)
        if not os.path.isfile(p):
            _fail(f'file {nm} not found in {cdir}')
        rec = man['certificates'].get(nm)
        if not isinstance(rec, dict) or 'sha256' not in rec:
            _fail(f'{nm} is not listed in MANIFEST.json')
        if sha256_file(p) != rec['sha256']:
            _fail(f'sha256 of {nm} differs from MANIFEST.json')
        J[nm] = json.load(open(p))
    out = dict(fmt='exact', btt=None, source_keys={})
    for q, locs in EXACT_KEYS.items():
        vals = []
        for f, k in locs:
            try:
                v = _get(J[f], k)
            except KeyError:
                _fail(f'key {f}:{k} (quantity {q}) not found')
            vals.append((f, k, v))
        if q == 'ubar_sha256':
            x = vals[0][2]
            if not (isinstance(x, str) and all(v == x for _, _, v in vals)):
                _fail('ubar_sha256 missing or inconsistent')
        else:
            for f, k, v in vals:
                if not isinstance(v, (str, int)) or isinstance(v, bool):
                    _fail(f'{f}:{k} is not a decimal, rational or hex string')
                if k.endswith('_hex') != str(v).strip().lower().startswith(('0x', '-0x')):
                    _fail(f'{f}:{k}: hex values are accepted exactly for the keys ending in _hex')
            xs = [_fr(v) for _, _, v in vals]
            if q == 'vartheta':
                x = min(xs)
            else:
                if max(xs) != min(xs):
                    _fail(f'{q}: different values in {[f for f, _, _ in vals]}')
                x = xs[0]
        out[q] = x
        out['source_keys'][q] = [f + ':' + k for f, k, _ in vals]
    flags = []
    for f, k in VERIFIED_KEYS:
        try:
            v = _get(J[f], k)
        except KeyError:
            _fail(f'key {f}:{k} not found')
        if not isinstance(v, bool):
            _fail(f'{f}:{k} is not a boolean')
        flags.append((f + ':' + k, v))
    # every other flag of this kind in the files read must be True as well
    for f, d in J.items():
        for k, v in _walk(d):
            if k.split('.')[-1] in ('verified', 'Z0_plus_Z1_lt_1', 'all_checks_passed', 'radii_polynomial_negative') \
                    and isinstance(v, bool) and (f, k) not in VERIFIED_KEYS:
                flags.append((f + ':' + k, v))
    prov = []
    for f, k in PROVISIONAL_KEYS:
        try:
            _get(J[f], k)
        except KeyError:
            _fail(f'key {f}:{k} not found')
    for f, d in J.items():
        for k, v in _walk(d):
            if k.split('.')[-1].lower().endswith('provisional'):
                if v is not False:
                    _fail(f'{f}:{k} = {v!r}; every provisional flag must be False')
                prov.append((f + ':' + k, v))
    out['verified'] = bool(flags) and all(v is True for _, v in flags) and all(v is False for _, v in prov)
    out['source_keys']['verified'] = flags
    out['source_keys']['provisional'] = prov
    ubs = [f for f in sorted(glob.glob(os.path.join(cdir, 'ubar*.json')))]
    ubs = [f for f in ubs if sha256_file(f) == out['ubar_sha256']]
    out['ubar_path'] = ubs[0] if ubs else None
    out['files'] = sorted(os.path.join(cdir, nm) for nm in names)
    out['manifest'] = man_path
    return out


def load(cdir, fmt='auto'):
    if fmt == 'auto':
        fmt = 'planA' if os.path.exists(os.path.join(cdir, 'step5_radii_certificate.json')) else 'exact'
    return load_planA(cdir) if fmt == 'planA' else load_exact(cdir)


if __name__ == '__main__':
    import sys
    from common_idx import dec_up
    C = load(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else 'auto')
    for k, v in C.items():
        print(k, dec_up(v, 20) if isinstance(v, Fr) else v)
