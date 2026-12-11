# Seven-Connectivity, Triple-Three-Cycle Mapping Cones, Depth-Two Acyclicity Squares, and Homological Barriers for Monotone Graph Evasiveness on Ten Vertices

Peiwei Wu and Qian Peng, December 11, 2026.

[Read the note](akr-evasiveness-n10-homological-barriers.pdf) | [LaTeX source](paper/main.tex) | [Verification script](verification/verify_n10_results.py)

Building on the fixed-point reduction of monotone graph evasiveness on $n = 10$ vertices to Pattern $B$ and its Alexander dual $B^*$ ([doi:10.5281/zenodo.25068270](https://doi.org/10.5281/zenodo.25068270)), this technical note records three topological theorems and three homological barriers clarifying the remaining gap toward the $n = 10$ Aanderaa–Karp–Rosenberg (AKR) conjecture. The $n = 10$ AKR conjecture remains open.

## Summary of proved theorems and barriers

- **Theorem A ($7$-Connectivity & Contractibility Equivalence):** Every Pattern-$B$ (and dual $B^*$) complex on $10$ vertices is $7$-connected, its reduced integral homology is supported solely in degrees $8$ through $34$, and integral acyclicity is equivalent to contractibility.
- **Theorem B (Exact $12$-Coordinate $\mathbb{F}_3[u]/(u^3)$ Mapping Cone for $g = 9$):** For the triple-$3$-cycle action $P = \langle(012)(345)(678)\rangle$, $\mathbb{F}_3$-acyclicity of $X^P$ is equivalent to $g_* - f_*: \widetilde{H}_q(V; \mathbb{F}_3) \to \widetilde{H}_q(U; \mathbb{F}_3)$ being an isomorphism in every degree, with relative complex $\operatorname{Cone}(tg - f)$ over $R = \mathbb{F}_3[u]/(u^3)$. Tensoring with $R/(u^j)$ ($j=1,2,3$) reproduces Betti vectors $(90,18), (180,36), (270,54)$ on `cp14_facets` and $(9,18,9), (18,36,18), (27,54,27)$ on `smith_facets` (enforcing $\ge 324$ and $\ge 108$ orbit-face edits), while an explicit $16$-facet Branch-BI witness (`data/facets_model400_BI.txt`) is $\mathbb{F}_3$-acyclic at both $j=1$ and $j=3$.
- **Theorem C (Depth-$2$ Four-Corner Acyclicity Square & Normalizer Orbits):** Edge transitivity forces homology isomorphisms along all four sides of $(K_{11}, K_{10}, K_{01}, K_{00})$, collapsing every mixed depth-$2$ schedule to simultaneous acyclicity of all six depth-$2$ state types (`MIXED_ALL6`). Exact orbit counts $t(k) = (37, 31, 27, 25, 25)$ for involutions and $(25, 21, 19, 18, 17, 16, 15)$ for $C_2^5$-normalizer partitions are proved alongside an $\mathbb{F}_2[u]/(u^2)$ $R$-linear null-homotopy criterion.
- **Barriers D1–D3:** Exact rational RREF over all $106$ trees and $657$ connected unicyclic graphs proves $d_{\mathrm{triv}} = d_{\mathrm{sgn}} = d^*_{\mathrm{triv}} = d^*_{\mathrm{sgn}} = 0$ in global degrees $8$ and $34$ across Base, BI, BII, and BIII (confirming Stanley full rank $19/19$ and $97/97$), while all $1{,}657$ prime-power rows across BI/BII/BIII, equivariant $C_2^5$ cones, and coupled Core-$400$ / `MIXED_ALL6` witnesses survive local Smith and Euler checks.

## Reproduce the verification

Run from the repository root using Python 3.8 or later (pure standard library, zero `assert` statements, byte-identical output under `-I -B` and `-O -I -B`, ~55 seconds):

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

## Authors and licenses

- Peiwei Wu. [ORCID](https://orcid.org/0009-0008-3096-1669)
- Qian Peng, corresponding author, qianpeng@student.unimelb.edu.au. [ORCID](https://orcid.org/0009-0009-2486-2485)

The manuscript, LaTeX source, and documentation are licensed under CC BY 4.0. The Python verification script and data files are licensed under the MIT license. [License text](LICENSE) | [Citation metadata](CITATION.cff)
