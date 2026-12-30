# Provenance

This file records how the paper was made. The numerical and C99 checks can be repeated from `code/`, and the formal comparison proofs from `lean/`.

Authoring model family: Gemini (Google)
Independent referee model families: ChatGPT (OpenAI), Qwen (Alibaba)

## Timeline

| Date | Step |
|:--|:--|
| 30 December 2026 | Proved the one-sign-change Wronskian monotonicity lemma, outer-boundary-cancelling Green comparison, Rellich-Hadamard free ratio monotonicity, and outer-wall supremum (Theorem 1), radial mode-crossing `lambda_2 / lambda_1` bound (Theorem 2), and non-radial disk-limit counterexample (Theorem 3). |
| 30 December 2026 | Built standalone Lean 4 project (`lean/AnnulusTwoSector/`, `lean/Challenge.lean` statement-audit interface) on Mathlib `v4.36.0` (0 `sorry` in `lean/AnnulusTwoSector/Comparison.lean`, standard axioms `[propext, Classical.choice, Quot.sound]`, `leanchecker` exit 0); built and verified zero-libm ISO C99 dyadic interval certifier (`-O0 == -O2 == UBSan+ASan`, `FMA=0`, 6/6 controls, 5/5 mutants rejected) across GCC 13.3 and GCC 15.2, plus pure-Python `mpmath`/NumPy verification and boundary scan. |
| 30 December 2026 | Ran independent cross-family adversarial priority audit and cross-family mathematical, code, and writing referee reviews across ChatGPT (OpenAI) and Qwen (Alibaba). |

## Not done

- No human referee has examined the proof.
- The Lean 4 module `lean/AnnulusTwoSector/Comparison.lean` formalizes the comparison algebra and ODE quotient steps (`sectorRatio_mono`, `fixedGround_outerWall`, `freeRatio_strictMono`, and scalar transitivity `annulus_ratio_chain`) taking regular Sturm-Liouville existence, positivity, endpoint derivatives, Green's identity, Rellich's identity, the Hadamard derivative formula, matching-radius existence/uniqueness, strictness on positive-measure potential subsets, outer-wall sharpness, free mode ordering, and disk-limit compactness as explicit hypotheses proved analytically in `paper.md`. `lean/Challenge.lean` is a compact 104-line statement-audit interface using `sorry` stubs matched against `AnnulusTwoSector` by `lean-challenge-check`.
- The C99 certifier covers the benchmark radii `r = 1/2`, `b in {3/4, 1}`, and sectors `j in {0, 1}`; arbitrary `(r, b, n, m)` and arbitrary `V >= 0` are proved analytically in `paper.md` and checked across finite test suites in `code/verify.py` and `code/boundary_scan.py`.

## Unformalized-Prose Lemma Inventory

| Lemma / Result | Status (new or cited) | Why not in Lean/C99 | Checked by independent referee family |
|---|---|---|---|
| Regular Sturm-Liouville existence, positivity, and endpoint slopes on `(r, b)` (Lemma 1) | cited (classical Sturm-Liouville theory) | shifted Sobolev coercivity, $W^{2,\infty}$ regularity, and Carathéodory uniqueness fed as explicit hypotheses to `sectorRatio_mono` | ChatGPT (OpenAI), Qwen (Alibaba) |
| Existence, uniqueness, and strict monotonicity of matched outer radius `b in (r, 1]` (Lemma 3) | new application of Poincaré and domain monotonicity | variational infimum continuity and Rayleigh-quotient monotonicity on `(r, 1]`; verified numerically in `results/verify.txt` | ChatGPT (OpenAI), Qwen (Alibaba) |
| Green pairing identity, strict positive-measure step in Proposition 4, Rellich identity `B_j - A_j = 2 L_j` (Lemma 4), and Hadamard derivative `-B_j / b` (Lemma 5) | new combination (classical identities adapted to sectors) | integration by parts, shooting analyticity, and domain scaling on `H^2(r, b) \cap H_0^1(r, b)`; Rellich verified to `< 1e-47` at `dps=50` in `results/verify.txt` | ChatGPT (OpenAI), Qwen (Alibaba) |
| Outer-wall sharpness `L_m(V_{M,eps}) -> L_m(0; b)` as `eps -> 0+` (Proposition 5) | new | weak `H_0^1` compactness and Rayleigh squeezing between `M 1_{(b, 1)}` and `(r, b)`; verified numerically in `results/verify.txt` | ChatGPT (OpenAI), Qwen (Alibaba) |
| Free mode ordering `L_1(0) < lambda_{0,2}(0)` via `R_{0,2}'` Rolle zeros (Lemma 6) | cited (Kiwan and El Soufi `[EK08, Lemma 2.1]`) | Sturm oscillation and domain monotonicity between Rolle critical points of `R_{0,2}`; verified in `results/verify.txt` | ChatGPT (OpenAI), Qwen (Alibaba) |
| Non-radial disk-limit breaking `(j_{1,1}/j_{0,1})^2 > L_1(0)/L_0(0)` for all `r in (0, 1)` (Theorem 3) | new combination (citing Ashbaugh-Benguria 1992) | radial scaling reduction to `freeRatio_strictMono`, logarithmic zero-capacity limit `r -> 0+`, and $k$-dimensional interior-disk min-max compactness; verified in `results/verify.txt` | ChatGPT (OpenAI), Qwen (Alibaba) |

## Cross-Family Adversarial Priority Audit

- Auditor model family: ChatGPT (OpenAI)
- Adjacent works audited (proof bodies and intermediate estimates checked): Ashbaugh-Benguria (1992) doi:10.2307/2946578, Benguria-Linde (2006) doi:10.1007/s00220-006-0041-1 (arXiv:math-ph/0511032), Kiwan-El Soufi (2008) doi:10.3934/cpaa.2008.7.1193 (arXiv:0712.2033), Harrell-Stubbe (2011) doi:10.1090/s0002-9947-2011-05252-9.
- Scope note: Inspected full proof bodies and intermediate estimates of the cited literature, not merely title/abstract keyword searches.
- Verdict: CLEAR on the two-sector conditional envelope and universal radial-potential ratio bound. Ashbaugh-Benguria (1992) establish the universal ball ratio `(j_{1,1}/j_{0,1})^2` via radial rearrangement and Chiti comparison; Benguria-Linde (`math-ph/0511032`, Theorem 2.1) compare Schrödinger ratios against a ball under radially increasing potential rearrangement; Kiwan-El Soufi (`arXiv:0712.2033`, Lemma 2.1) establish the unweighted free annulus ordering `L_1(0) < lambda_{0,2}(0)` (explicitly credited at Lemma 6); Harrell-Stubbe (2011) derive commutator trace identities. None establish the two-sector conditional fixed-ground envelope on a fixed-hole annulus or prove that `lambda_2(V)/lambda_1(V) <= L_1(0)/L_0(0)` for all bounded measurable radial `V >= 0` across radial mode crossings.

## Authorship

The author is Michaël Perreault. The use of AI is stated in the paper.
