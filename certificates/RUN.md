# Final run (29 Nov 2026)

Made from a fresh copy of the release repository (`~/shrinking_torus_release2` on polar, identical in its code to
this repository), with the published A′ (Â, S and `aprime_aprime.json`, sha256 840069883a0c…21aa and 2947a839…dbae):

```
python -m shrinking_torus.verify --mode full --out /scratch/universal/spalasek/shrinking_torus/final_run2 \
  --aprime-dir /scratch/universal/spalasek/shrinking_torus/exact/existence --executor slurm \
  --sbatch-extra="--exclude=polar01,polar07,polar08,polar09" --z0-cores 6 --z1-cores 4 --quick-cores 16 --threads 16
```

The run directory, which is not included here, also contains the generated submission script, the job list, the slurm
accounting and the slurm logs. The final quick-mode job (post, rot, index, assembly) was restricted to the nodes with Xeon Gold 6242R CPUs
(polar04/05, the CPU of the earlier index runs) by an `--exclude` of the other nodes in the generated script, so that the
LAPACK matrices Y, and hence the reported Arb margins, reproduce the values of the earlier runs; any Y is admissible.

| step | job | cores | wall time |
|---|---|---|---|
| multiplier grid (`prep_as.py`) | 433088 | 2 | 3 min |
| exact residual (`ex_step2.py`) | 433089 | 2 | 2 min |
| α, Y0 (`ex_alpha.py`, including the sha256 of Â) | 433090 | 4 | 3 min |
| Z0 tiles (`ex_z0_tile.py`, 12 tasks, each with the FLINT self-test at 4096 × 45813 × 4096, about 11 min) | 433091 | 12 × 6 | 29–60 min |
| Z1 columns (`z1_cols.py`, 9 tasks) | 433092 | 9 × 4 | 8–16 min |
| Z1 (`z1_final.py`) | 433093 | 1 | 0.5 min |
| Z0 reduction, radii, manifest | 433094–433096 | 4, 1, 1 | 1 min |
| quick mode: step 6 both tori, rotational chain, index chain, assembly | 433097 | 16 | 5 min |

Wall time from submission (20:41) to the assembled certificate (21:51): 70 min, with at most 112 cores, about 70
core-hours in all. Verdict: ALL 153 CHECKS PASS. Every certified value is identical to that of an earlier run made before the
last changes to the code; the step JSONs of this run contain the additional fields `flint_versions`, `flint_selftest_shape`, `tile_conditions` and the three additional checks
`slices_inputs` (Z1), `Z1_not_provisional` and `sigma_bar_ge_1` (radii).

`CERTIFICATE.json` and `CERTIFICATE.md` were later re-assembled from the same step files (30 Nov 2026) by a version of
`assemble.py` that also recomputes the decisive inequalities from the reported values and compares the sha256 of the step
files with the manifests: ALL 176 CHECKS PASS, with every certified value unchanged.
