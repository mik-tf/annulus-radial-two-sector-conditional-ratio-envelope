---
title: "Ring Drums with Radial Weights: Why Two Vibrational Modes Always Respect the Empty Annulus Ratio"
author: "Michaël Perreault"
description: "A plain-English introduction to why adding any nonnegative radial weight to a ring-shaped drum can never raise its excited-to-ground frequency ratio above the unweighted ring."
date: "2026-12-31"
format: "article"
toc: false
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Ring drums with radial weights"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** Stretch a circular membrane over a flat ring with a fixed central hole, and clamp both the inner and outer rims. Every vibration separates into angular ripples around the ring. How does stiffening the membrane in a radially symmetric way affect the ratio between higher and lower vibrational energies? Even when an internal ring-shaped barrier reshuffles which mode comes second, the ratio of the first excited energy to the ground energy can never exceed that of the unweighted ring. It accompanies the research paper *Two-Sector Conditional Fixed-Ground Envelope and Universal Ratio Bound for the Two-Dimensional Dirichlet Annulus with Radial Nonnegative Potentials*.

**Keywords.** Dirichlet Laplacian, vibrating annulus, eigenvalue ratios, radial potentials, mode crossings.

*Version 1.0.1, 2026-12-31. DOI: [10.5281/zenodo.25837378](https://doi.org/10.5281/zenodo.25837378). Preprint. CC BY 4.0.*

# Ring drums and angular ripples {#sec.intro}

Consider a flat circular drum with a concentric hole of radius $r \in (0, 1)$ cut from its center and an outer radius of $1$. Both the inner and outer edges are held fixed. Its natural vibration frequencies squared are the Dirichlet eigenvalues $0 < \lambda_1 < \lambda_2 \le \lambda_3 \le \dots$ of the Laplacian $-\Delta$.

For a solid circular disk without a hole, Ashbaugh and Benguria [AB92] proved the celebrated Payne-Polya-Weinberger conjecture: the ratio $\lambda_2 / \lambda_1$ is maximized by the free disk, with exact value $(j_{1,1}/j_{0,1})^2 \approx 2.5387$. Benguria and Linde [BL06] extended second-eigenvalue ratio bounds to Dirichlet Schrödinger operators under radially increasing rearrangement assumptions, Kiwan and El Soufi [EK08] analyzed the unweighted annulus mode order, and Harrell and Stubbe [HS11] developed general commutator trace identities for eigenvalue ratios. When a central hole is present and a radial potential $V(|x|) \ge 0$ acts like a radially symmetric stiffness or barrier on the membrane, a natural question arises: can any radial barrier push $\lambda_2 / \lambda_1$ above the free unweighted ring value, or does the free ring still maximize every two-sector ratio?

# Shrinking the outer rim instead {#sec.shrink}

Because the membrane and the stiffness $V(|x|)$ are rotationally symmetric, every vibration factors into a radial profile $R(x)$ and an angular wave $\cos(j\theta)$ or $\sin(j\theta)$ labeled by an integer angular momentum $j = 0, 1, 2, \dots$. The centrifugal barrier $j^2/x^2$ pushes higher angular modes outward toward the outer rim, away from the center hole.

Suppose we compare two angular sectors $0 \le n < m$, with lowest energies $L_n(V)$ and $L_m(V)$. Because adding a nonnegative weight $V \ge 0$ raises every energy, $L_n(V) \ge L_n(0)$. We can match that exact ground energy $L_n(V)$ on an unweighted ring simply by shrinking the outer radius from $1$ down to a unique smaller radius $b \in (r, 1]$ so that $L_n(0; b) = L_n(V)$.

The central finding of the paper is a tight conditional comparison at that matched ground energy:
$$L_m(V) \le L_m(0; b),$$
with strict inequality whenever $V$ is not almost everywhere zero. Moreover, concentrating the potential into a tall, thin ring-shaped wall just inside radius $b$ drives $L_m(V)$ arbitrarily close to $L_m(0; b)$ while holding $L_n(V) = L_n(0; b)$ fixed. Thus the unweighted shrunk ring $(r, b)$ is the exact tight envelope for sector $m$ at fixed sector-$n$ energy.

![Universal ratio ceiling of the unweighted annulus $L_1(0)/L_0(0)$ as a function of inner hole radius $r$, staying strictly below the Ashbaugh-Benguria disk limit $(j_{1,1}/j_{0,1})^2 \approx 2.539$. Green squares illustrate radial barriers at $r = 0.25$ remaining safely under the radial ceiling.](figures/fig1_annulus_modes_intro.png){width=94%}

<!-- audio-description
Figure 1 plots the ratio L_1(0)/L_0(0) against the inner radius r from 0 to 0.85 as a decreasing solid blue curve starting below the horizontal dashed orange line at the disk limit (j_{1,1}/j_{0,1})^2 = 2.539. Two green square markers at r = 0.25 representing a radial step barrier and a double-well radial barrier lie cleanly below the blue curve.
-->

As Figure 1 shows, every tested radial barrier remains well below the unweighted annulus curve across the entire range of hole sizes.

# Why mode crossings never break the ceiling {#sec.crossing}

On the unweighted annulus, the first excited mode always belongs to angular sector $j = 1$, so $\lambda_2(0) = L_1(0)$. Adding a tall radial wall near the middle of the ring can split the $j = 0$ radial ground well into two nearly symmetric halves, pulling the second $j = 0$ eigenvalue $\lambda_{0,2}(V)$ *below* $L_1(V)$.

Even across such a mode crossing, the true second eigenvalue always satisfies $\lambda_2(V) = \min(L_1(V), \lambda_{0,2}(V)) \le L_1(V)$. Combining the conditional envelope with the Rellich boundary identity shows that $L_1(0; b)/L_0(0; b)$ increases strictly as $b$ grows toward $1$. Chaining these inequalities yields
$$\frac{\lambda_2(V)}{\lambda_1(V)} \le \frac{L_1(V)}{L_0(V)} \le \frac{L_1(0; b)}{L_0(0; b)} \le \frac{L_1(0)}{L_0(0)},$$
with equality if and only if $V = 0$ almost everywhere.

# Why radial symmetry matters {#sec.nonradial}

As Figure 1 shows, $L_1(0)/L_0(0)$ decreases strictly with the inner radius $r$ and approaches the disk ratio $(j_{1,1}/j_{0,1})^2 \approx 2.5387$ as $r \to 0^+$. If the potential $V$ is allowed to depend on angle as well as radius, one can build a high wall everywhere except inside a small off-center circular pocket inside the ring. In the high-wall limit, the vibration localizes inside that circular pocket, so $\lambda_2 / \lambda_1$ approaches the full disk ratio $(j_{1,1}/j_{0,1})^2$, strictly breaking the radial ring bound $L_1(0)/L_0(0)$ for every $r \in (0, 1)$.

# Scope and verification {#sec.scope}

The theorems cover every concentric planar annulus $A_r$ with $0 < r < 1$ and every bounded measurable radial potential $V \ge 0$ with Dirichlet boundary conditions. Negative potentials ($V < 0$), non-radial potentials (which break the bound as shown above), and higher-dimensional spherical shells lie outside the scope of the paper. The core comparison steps (`sectorRatio_mono`, `fixedGround_outerWall`, `freeRatio_strictMono`, and `annulus_ratio_chain`) are formalized with zero `sorry` in `lean/AnnulusTwoSector/Comparison.lean` on Mathlib under explicit ODE and Green/Rellich hypotheses, accompanied by a compact `Challenge.lean` statement-audit interface, a zero-libm ISO C99 dyadic interval certifier at $r = 1/2$, and 50-digit numerical verification.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Mark S. Ashbaugh and Rafael D. Benguria, whose universal ball ratio theorem in *A sharp bound for the ratio of the first two eigenvalues of Dirichlet Laplacians and extensions* [AB92] is the starting point of the annular comparison studied here.

# Use of AI {#sec.ai .unnumbered}

ChatGPT (OpenAI), Gemini (Google) and Qwen (Alibaba) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

*Two-Sector Conditional Fixed-Ground Envelope and Universal Ratio Bound for the Two-Dimensional Dirichlet Annulus with Radial Nonnegative Potentials*, Michaël Perreault. Research paper, version 1.0, 2026-12-30 (in the same archive as this text). It contains the complete proofs, the Lean 4 project, the C99 interval certifier, and the verification scripts.

# References {#sec.refs .unnumbered}

- **[AB92]** M. S. Ashbaugh and R. D. Benguria, *A sharp bound for the ratio of the first two eigenvalues of Dirichlet Laplacians and extensions*, Ann. of Math. **135** (1992), no. 3, 601-628, doi:10.2307/2946578.
- **[BL06]** R. D. Benguria and H. Linde, *A Second Eigenvalue Bound for the Dirichlet Schrödinger Operator*, Commun. Math. Phys. **267** (2006), 741-755, doi:10.1007/s00220-006-0041-1, arXiv:math-ph/0511032.
- **[EK08]** R. Kiwan and A. El Soufi, *Where to place a spherical obstacle so as to maximize the second Dirichlet eigenvalue*, Commun. Pure Appl. Anal. **7** (2008), 1193-1201, doi:10.3934/cpaa.2008.7.1193, arXiv:0712.2033.
- **[HS11]** E. M. Harrell II and J. Stubbe, *Trace identities for commutators, with applications to the distribution of eigenvalues*, Trans. Amer. Math. Soc. **363** (2011), 6385-6405, doi:10.1090/s0002-9947-2011-05252-9.
