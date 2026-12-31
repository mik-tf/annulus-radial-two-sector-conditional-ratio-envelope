# Two-Sector Conditional Fixed-Ground Envelope and Universal Ratio Bound for the Two-Dimensional Dirichlet Annulus with Radial Nonnegative Potentials

Michaël Perreault, ORCID [0009-0003-0017-7658](https://orcid.org/0009-0003-0017-7658), Independent researcher.

Version 1.0.1, 2026-12-31.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25837378.svg)](https://doi.org/10.5281/zenodo.25837378)

Archived at [doi:10.5281/zenodo.25837378](https://doi.org/10.5281/zenodo.25837378).

Fix `0 < r < 1` and let `V >= 0` be any bounded measurable radial potential on the planar Dirichlet annulus `A_r = {x in R^2 : r < |x| < 1}`. Writing `L_j(V; b)` for the first radial Dirichlet eigenvalue in angular momentum sector `j >= 0` on `(r, b)` and `L_j(V) = L_j(V; 1)`, we prove a sharp conditional envelope between any two angular sectors `0 <= n < m` and a universal upper bound for the full annulus ratio `lambda_2(V) / lambda_1(V)`.

## Main results

- **Two-sector conditional envelope and outer-wall supremum.** For every `0 <= n < m`, there is a unique matched outer radius `b in (r, 1]` with `L_n(0; b) = L_n(V)`. Then `L_m(V) <= L_m(0; b)` and `L_m(V) / L_n(V) <= L_m(0; b) / L_n(0; b) <= L_m(0) / L_n(0)`. Equality in the full-annulus ratio holds if and only if `V = 0` a.e.; for `V != 0`, `L_m(V) < L_m(0; b)` strictly, yet `L_m(0; b)` is the sharp conditional supremum at every ground level `L_n(V) > L_n(0)`, approached asymptotically by outer step barriers `V = M 1_{(b - eps, 1)}` as `eps -> 0+`.
- **Universal `lambda_2 / lambda_1` bound across radial mode crossings.** Even when an interior radial barrier pushes the second radial `j = 0` eigenvalue `lambda_{0,2}(V)` below `L_1(V)`, the true Dirichlet ratio satisfies `lambda_2(V) / lambda_1(V) = min(L_1(V), lambda_{0,2}(V)) / L_0(V) <= L_1(V) / L_0(V) <= L_1(0) / L_0(0) = (k_{1,1}(r) / k_{0,1}(r))^2`, with equality if and only if `V = 0` a.e.
- **Essential role of radiality.** Dropping radiality allows non-radial barriers outside an interior disk `B_rho(x_0) subset A_r` to drive `lambda_2 / lambda_1` toward the Ashbaugh-Benguria disk limit `(j_{1,1} / j_{0,1})^2 = 2.53873397...`, which strictly exceeds `L_1(0) / L_0(0)` for every `r in (0, 1)`.

Negative potentials (`V < 0`) and higher-dimensional spherical shells lie outside the scope of this research paper.

## Contents

| Path | What it is |
|:--|:--|
| `paper.md`, `annulus-radial-two-sector-conditional-ratio-envelope.pdf` | the research paper |
| `intro/intro.md`, `intro/intro.pdf` | an introduction for non-specialists |
| `lean/` | Lean 4 comparison library (`Comparison.lean`, `0` `sorry`) and `Challenge.lean` interface on Mathlib v4.36.0 |
| `code/` | zero-libm C99 dyadic interval certifier, Python verification, boundary scan, and figure scripts |
| `figures/` | the three figures, as PDF and PNG |
| `results/` | archived check outputs, Lean build log, and file checksums |
| `PROVENANCE.md` | how the paper was made |

## Verification

```
pip install -r code/requirements.txt
make check      # zero-libm C99 certifier (-O0 == -O2 == UBSan, FMA=0) + Python checks
make figures    # redraws all figures
make pdf        # compiles the paper and intro PDFs
make lean       # needs elan; verifies Lean 4 proofs and leanchecker
```

The Lean 4 proof library (`lean/AnnulusTwoSector/Comparison.lean`) builds cleanly (`0` `sorry`, `0` `native_decide`, standard axioms `[propext, Classical.choice, Quot.sound]`, `leanchecker` exit `0`) and verifies the four comparison lemmas (`sectorRatio_mono`, `fixedGround_outerWall`, `freeRatio_strictMono`, `annulus_ratio_chain`) under explicit Sturm-Liouville and Green/Rellich/Hadamard hypotheses, with `lean/Challenge.lean` providing the compact statement-audit interface. The zero-libm ISO C99 certifier (`code/certify_annulus.c`) certifies rational eigenvalue and ratio intervals at `r = 1/2`, `b in {3/4, 1}` with byte-identical `-O0 == -O2 == UBSan+ASan` output across GCC 13.3 and GCC 15.2 and 6/6 control and 5/5 mutant selftests.

## Cite as

Michaël Perreault, *Two-Sector Conditional Fixed-Ground Envelope and Universal Ratio Bound for the Two-Dimensional Dirichlet Annulus with Radial Nonnegative Potentials*, research paper, version 1.0.1, 2026. See `CITATION.cff`.

## Licenses

The text and figures are licensed under CC BY 4.0 (`LICENSE-paper.md`). The accompanying code and Lean project are licensed under the MIT License (`LICENSE`).
