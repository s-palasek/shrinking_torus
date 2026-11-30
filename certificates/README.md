# Certificates

Byte copies of the output JSONs (and the logs of step 6) of the final run, made from a copy of this repository with
`python -m shrinking_torus.verify --mode full --aprime-dir DIR --executor slurm` and the published A′ (polar cluster,
Princeton Mathematics, 29 Nov 2026), and the assembled certificate. `RUN.md` lists the jobs and the wall time.

| directory | content | written by |
|---|---|---|
| `existence/` | existence proof for the D3 × Z2 torus: `z1prep_prep.json` (exact multipliers, integer grid), `ex_s2.json` (exact residual), `aprime_aprime.json` (A′), `ex_alpha.json` (α constants, Y0), `ex_z0.json` (Z0), `z1_z1.json` (Z1), `ex_radii.json` (Z2 and the radii polynomial), `MANIFEST.json` (sha256 of every run file, including the 16.8 GB Â), `ubar_T250.json` | `src/shrinking_torus/existence/` |
| `existence/kernel_tests/` | full-size run (30 Nov 2026) of the integer-kernel tests on the inputs of the final run: exact grid and multiplier checks, exact convolution of the 16 published columns of D against `kernel_int` on all 5394702 band rows (no failure), column sums against Python integers; outputs, slurm logs and `README.md` | `existence/test_kernel_int.py`, `existence/test_kernel_cols.py` |
| `post/` | step 6 for both tori (`d3_*`, `rot_*`: immersion, Gaussian integrals, perturbation lemma, conformal modulus), the entropy comparison `step7_entropy_comparison.json`, `MANIFEST.json` and `logs/` | `post/post.py`, `rot/step7_compare.py` |
| `rot/` | existence proof for the torus of revolution, steps 2–5, steps 6 and 7 of the same run (byte copies of the files in `post/`), the step logs and its `MANIFEST.json` (with the comparison of every recorded code hash with the code) | `src/shrinking_torus/rot/` |
| `index/` | Morse index and nullity: `s2_exact.json`, `s3_eps.json`, `sector_*.json` (six sectors), `s5_float_checks.json` (not rigorous), `index_certificate.json`, `MANIFEST.json`, `envinfo.json`, and the polynomial `g_K200.json` | `src/shrinking_torus/index/` |
| `CERTIFICATE.json`, `CERTIFICATE.md` | all checks grouped by the statements of the paper, derived checks, checksums, verdict | `python -m shrinking_torus.verify --mode assemble` |

Paths inside the JSONs (`input_files`, `run_dir`) refer to the cluster run directories; files are identified by sha256.
