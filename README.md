# A shrinking torus without rotational symmetry: code and certificates

This repository contains the programs and the certificates of the computer-assisted proofs in

> Stan Palasek, *A shrinking torus without rotational symmetry*, preprint (2026).

Every bound used in the proofs is computed in exact integer or rational arithmetic (Python integers, FLINT) or in Arb
ball arithmetic. Floating point is used only to produce approximate data (approximate solutions and approximate
inverses), which the proofs treat as arbitrary inputs. The verdict, and every verified inequality grouped by the
statements of the paper, are in `certificates/CERTIFICATE.md`.

The approximate inverse A′ of the existence proof (16.8 GB) is not in this repository. It is in the Zenodo record
[doi:10.5281/zenodo.24667700](https://doi.org/10.5281/zenodo.24667700), together with a snapshot of this repository.

## Contents

```
src/shrinking_torus/
  existence/   existence of the D3 x Z2 torus (Newton-Kantorovich)
  post/        embeddedness, symmetry group, entropy and conformal type of both tori
  rot/         existence of the torus of revolution
  index/       Morse index and nullity
  rigorous/    exact arithmetic used by index/
  verify.py    driver; assemble.py collects all checks into the certificate
data/          approximate solutions and other inputs (see data/README.md)
certificates/  output of the final run and the assembled certificate (see certificates/README.md)
```

## Checking the proofs

Install with Python 3.12 and the pinned versions of `requirements.txt`, for example `pip install -e .` in a clone.
There are three levels of checking.

```
# seconds: rebuild the certificate from the shipped outputs
python -m shrinking_torus.verify --mode assemble --certs certificates --out /tmp/cert

# about 5 minutes on 16 cores: rerun everything except the existence proof of the D3 x Z2 torus,
# whose radius is taken from certificates/existence
python -m shrinking_torus.verify --mode quick --out runs/quick --threads 8

# cluster, about 70 core-hours: rerun everything; DIR holds aprime_Ahat.npy and aprime_S.npy from Zenodo
# and a copy of certificates/existence/aprime_aprime.json
python -m shrinking_torus.verify --mode full --out runs/full --aprime-dir DIR --executor slurm
```

The quick and full modes compare every check with `certificates/`, and every mode exits with a nonzero status unless the
assembled certificate is certified. The full mode needs nodes with about 100 GB of memory and 17 GB of disk, and
`--sbatch-extra` passes site options to sbatch. In addition, `python scripts/check_code_hashes.py` compares the code
hashes recorded in the certificates with the files of this repository, `python scripts/check_paper_numbers.py TEX
certificates/CERTIFICATE.json` compares the numbers stated in the paper with the certified bounds, and
`python -m pytest tests` runs the tests (1–2 minutes).

The parts of the code that go beyond library arithmetic, and so deserve the closest review, are the integer kernel
`existence/kernel_int.py` (machine integers with explicit overflow bounds) and the direct interface to FLINT's matrix
memory `existence/flintmat.py`.

## License

MIT (see `LICENSE`).
