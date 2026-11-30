"""Compare the code hashes recorded in the certificates with the code files of this repository.
usage: python scripts/check_code_hashes.py [CERT_ROOT] [--quiet]      (default CERT_ROOT: certificates/)
Exit status 0 iff no file used by a step differs from the recorded version."""
import os, sys
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(R, 'src'))
from shrinking_torus.hashes import check_all  # noqa: E402

args = [a for a in sys.argv[1:] if not a.startswith('--')]
quiet = '--quiet' in sys.argv
res = check_all(args[0] if args else os.path.join(R, 'certificates'))
for r in res['results']:
    tag = 'OK  ' if not r['mismatches'] else 'DIFF'
    if not quiet or r['mismatches']:
        print(f"{tag} {r['file']:45s} {r['matched']}/{r['recorded']} recorded code hashes match")
    for m in r['mismatches']:
        how = {True: 'USED by the writing script', False: 'not imported by the writing script', None: ''}[m['used']]
        print(f"       {m['key']}: {m['status']} {how}" + (f" ({m['note']})" if m.get('note') else ''))
print('code hashes: ' + ('consistent' if res['ok'] else 'INCONSISTENT: %s' % res['serious']))
sys.exit(0 if res['ok'] else 1)
