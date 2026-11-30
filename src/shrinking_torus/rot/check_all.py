"""Collect the 'checks' lists of all step JSONs of a run directory; exit 0 iff every check passes.
usage: python check_all.py RUN_DIR"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, os, json
names = ['step2_exact.json', 'step3_linear.json', 'step4_z1.json', 'step5_radii_certificate.json', 'step6_postprocessing.json',
         'step7_entropy_comparison.json']
ok = True
for nm in names:
    p = os.path.join(sys.argv[1], nm)
    if not os.path.exists(p):
        print('MISSING', nm); ok = False; continue
    for c in json.load(open(p)).get('checks', []):
        print('%-5s %-30s %-24s %s' % ('PASS' if c['pass'] else 'FAIL', nm, c['name'], c['value']))
        ok &= bool(c['pass'])
print('ALL CHECKS PASS' if ok else 'SOME CHECK FAILED')
sys.exit(0 if ok else 1)
