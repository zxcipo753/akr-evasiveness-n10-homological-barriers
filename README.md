# Seven-Connectivity, Triple-Three-Cycle Mapping Cones, Depth-Two Acyclicity Squares, and Homological Barriers for Monotone Graph Evasiveness on Ten Vertices

Peiwei Wu and Qian Peng, v1.0.1, December 11, 2026.

[Read the note](akr-evasiveness-n10-homological-barriers.pdf) | [LaTeX source](paper/main.tex) | [Verification script](verification/verify_n10_results.py)

A non-evasive monotone graph property on ten vertices would have to pass both global and fixed-point homology tests. We study these tests for Pattern B and its Alexander dual. Both complexes are 7-connected, their reduced integral homology is supported in degrees 8 through 34, and integral acyclicity is equivalent to contractibility. For three disjoint 3-cycles we express the relative chains as a mapping cone on twelve coordinates over F₃[u]/(u³). This gives three interval tests and lower bounds of 324 and 108 orbit-face edits for two witnesses. We also prove a depth-two acyclicity square and an equivariant null-homotopy criterion for index-two steps. A census of 106 trees and 657 connected unicyclic graphs gives zero inclusion ranks for the trivial and sign components in degrees 8 and 34 for all four nested branch intervals. These tests leave the ten-vertex evasiveness problem open.

The starting profile comes from [Wu and Peng, Fixed-point restrictions and homology obstructions](https://doi.org/10.5281/zenodo.25068270). The full D2 and D3 scans are reported separately and are not reproduced by these files.

## Reproduce the verification

Run from the repository root using Python 3.10 or later (pure standard library, zero `assert` statements, byte-identical output under `-I -B` and `-O -I -B`):

```sh
OMP_NUM_THREADS=1 python3 -I -B verification/verify_n10_results.py
OMP_NUM_THREADS=1 python3 -O -I -B verification/verify_n10_results.py
```

## Build the manuscript

```sh
shasum -a 256 -c SHA256SUMS.txt
SOURCE_DATE_EPOCH=1796947200 tectonic paper/main.tex
cmp paper/main.pdf akr-evasiveness-n10-homological-barriers.pdf
```

## Lean 4 companion

The companion covers all twelve parts of Theorems 2.1, 3.1, 4.1 and 5.1. In 3.1(3) the rotated inclusion must define the cone at each endpoint. The rank theorem assumes nested bounds. The Python witnesses check this nesting separately. The Betti tables, Remark 4.2 and the D2 and D3 reports lie outside the Lean proofs.

`AKRBarriers-lean4-e2e-v101.tar.gz` has SHA-256 `67b8615d36e452a5ce52059ccee3bcb5c6c3e0835db101f286dcd63ec8c60659`.

With Python 3.12, start in the repository root with the archive in its parent directory. Use an empty extraction directory. These commands check the recorded replays, exported declarations, manuscript and theorem inventory. See the extracted README for the separate instructions for a fresh kernel replay.

```sh
shasum -a 256 ../AKRBarriers-lean4-e2e-v101.tar.gz
mkdir ../AKRBarriers
python3 -m tarfile --filter data -e ../AKRBarriers-lean4-e2e-v101.tar.gz ../AKRBarriers
python3 -I -B ../AKRBarriers/verify_artifacts.py .
python3 -I -B ../AKRBarriers/check_scope.py .
```

## Authors and licenses

- Peiwei Wu
- Qian Peng, corresponding author, qianpeng@student.unimelb.edu.au

The manuscript, LaTeX source, and documentation are licensed under CC BY 4.0. The Python verification script and data files are licensed under the MIT license. [License text](LICENSE) | [Citation metadata](CITATION.cff)
