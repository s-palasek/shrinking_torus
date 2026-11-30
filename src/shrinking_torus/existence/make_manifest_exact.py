"""Collect the certificate of the float-free existence proof and write MANIFEST.json.
Copies the result JSONs (and ubar_T250.json) of run_dir to cert_dir (bytes unchanged) and writes cert_dir/MANIFEST.json with
path, sha256 and size of every file of run_dir (including A' = aprime_Ahat.npy, 16.8 GB, which is not copied), of every
certificate file, and the sha256 of every code file of the existence code directory.
usage: make_manifest_exact.py run_dir cert_dir"""
if not __debug__:
    raise SystemExit('the assertions are part of the verification: do not run with python -O or PYTHONOPTIMIZE')
import sys, os, json, shutil, time, glob
import exlin as L

run, cert = sys.argv[1], sys.argv[2]
os.makedirs(cert, exist_ok=True)
names = ['ubar_T250.json'] + sorted(os.path.basename(f) for f in glob.glob(os.path.join(run, '*.json')) if not f.endswith('ubar_T250.json'))
for f in names:
    shutil.copyfile(os.path.join(run, f), os.path.join(cert, f))
run_files = sorted(os.path.relpath(os.path.join(d, f), run) for d, _, fs in os.walk(run) for f in fs)
man = dict(readme="Manifest of the float-free existence certificate (make_manifest_exact.py). run_files: path, sha256 and size "
           "of every file of the run directory (Ubar, A' = aprime_Ahat.npy with aprime_S.npy, the exact pickles, tile data, result "
           "JSONs); certificates: the same for the files of this directory, which are byte copies of the run JSONs; code_sha256: every "
           "code file of the existence code directory at manifest time. The proof uses A' only through (Ahat, S) identified by their sha256.",
           created=time.strftime('%Y-%m-%d %H:%M:%S %Z'), run_dir=os.path.abspath(run),
           ubar_T250_json=L.sha256_file(os.path.join(run, 'ubar_T250.json')),
           run_files={f: L.file_record(os.path.join(run, f)) for f in run_files},
           certificates={f: L.file_record(os.path.join(cert, f)) for f in names},
           code_sha256=L.code_sha256())
L.dump_json(man, os.path.join(cert, 'MANIFEST.json'))
print(json.dumps({k: v for k, v in man.items() if k not in ('readme', 'run_files')}, indent=1))
