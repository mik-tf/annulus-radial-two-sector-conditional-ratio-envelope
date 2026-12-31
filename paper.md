---
title: "Two-Sector Conditional Fixed-Ground Envelope and Universal Ratio Bound for the Two-Dimensional Dirichlet Annulus with Radial Nonnegative Potentials"
description: "For any bounded nonnegative radial potential on a 2D Dirichlet annulus, we prove a sharp conditional two-sector eigenvalue envelope at matched ground energy, strict outer-radius monotonicity of free sector ratios, a universal excited-to-ground ratio bound across radial mode crossings, and sharp non-radial breaking toward the disk limit."
author: "Michaël Perreault"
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
header_title: "Two-sector annulus eigenvalue ratio envelope"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** Fix $r \in (0, 1)$ and let $V \ge 0$ be any bounded measurable radial potential on the planar Dirichlet annulus $A_r = \{x \in \mathbb{R}^2 : r < |x| < 1\}$. Writing $L_j(V; b)$ for the first radial Dirichlet eigenvalue in angular momentum sector $j \ge 0$ on $(r, b)$ and $L_j(V) = L_j(V; 1)$, we prove that for every pair $0 \le n < m$ and the unique effective outer radius $b \in (r, 1]$ matching $L_n(0; b) = L_n(V)$, one has $L_m(V) \le L_m(0; b)$ and $L_m(V)/L_n(V) \le L_m(0; b)/L_n(0; b) \le L_m(0)/L_n(0)$. Equality in the full-annulus ratio holds if and only if $V = 0$ almost everywhere. For nonzero $V \ge 0$, strict inequality $L_m(V) < L_m(0; b)$ holds, yet $L_m(0; b)$ is the sharp conditional supremum at every ground level above $L_n(0)$, approached by concentrating outer step barriers. Combining this conditional envelope with the Rellich boundary identity and a mode-ordering argument yields the universal excited-to-ground ratio bound $\lambda_2(V)/\lambda_1(V) \le L_1(0)/L_0(0)$ across arbitrary radial mode crossings. Finally, radiality is essential: non-radial barriers outside an interior disk approach the Ashbaugh-Benguria disk ratio $(j_{1,1}/j_{0,1})^2$, strictly exceeding $L_1(0)/L_0(0)$ for every $r \in (0, 1)$.

**Keywords.** Dirichlet Laplacian, annulus eigenvalues, eigenvalue ratios, radial potentials, Sturm-Liouville comparison, Rellich identity, mode crossings.

**MSC 2020.** 35P15 (primary); 35P20, 34B24, 47A75 (secondary).

*Version 1.0.1, 2026-12-31. DOI: [10.5281/zenodo.25837378](https://doi.org/10.5281/zenodo.25837378). Research paper. The text is licensed under CC BY 4.0; the accompanying code is MIT-licensed.*

```{=latex}
\newtheorem{proposition}[theorem]{Proposition}
\theoremstyle{remark}
\newtheorem{remark}[theorem]{Remark}
```

# Introduction {#sec.intro}

## Setup and main results {#sec.setup}

Fix an inner radius $r \in (0, 1)$ and let $A_r = \{x \in \mathbb{R}^2 : r < |x| < 1\}$ be the planar concentric annulus. Let $V \in L^\infty((r, 1))$ be real-valued and nonnegative almost everywhere ($V \ge 0$ a.e.), identified with the radial potential $x \mapsto V(|x|)$ on $A_r$. Consider the self-adjoint Dirichlet Schrödinger operator
$$H(V) = -\Delta + V(|x|) \qquad \text{with form domain } H_0^1(A_r) \subset L^2(A_r),$$
and discrete Dirichlet spectrum $0 < \lambda_1(V) < \lambda_2(V) \le \lambda_3(V) \le \cdots$ counted with multiplicity.

In polar coordinates $(x, \theta) \in (r, 1) \times [0, 2\pi)$, the Hilbert space $L^2(A_r)$ decomposes orthogonally into angular momentum sectors $L^2(A_r) = \bigoplus_{j=0}^\infty \mathcal{H}_j$, where $\mathcal{H}_0$ consists of radial functions $R(x)$ and each $\mathcal{H}_j$ ($j \ge 1$) is spanned by $R(x)\cos(j\theta)$ and $R(x)\sin(j\theta)$. For any outer radius $b \in (r, 1]$ and integer $j \ge 0$, the reduced radial operator $H_j(V; b)$ acts in $L^2((r, b); x\,dx)$ with form domain $H_0^1((r, b); x\,dx)$ and operator domain $H^2((r, b)) \cap H_0^1((r, b))$ via the regular Sturm-Liouville differential expression
$$-\frac{1}{x}\bigl(x R'(x)\bigr)' + \left(\frac{j^2}{x^2} + V(x)\right) R(x) = \lambda R(x), \qquad R(r) = R(b) = 0. \tag{1}$$
Because $0 < r < b \le 1$ keeps the weight $x \in [r, b]$ bounded away from zero and $j^2/x^2 + V(x) \in L^\infty((r, b))$, each sector operator $H_j(V; b)$ has a simple discrete spectrum
$$0 < \lambda_{j,1}(V; b) < \lambda_{j,2}(V; b) < \cdots.$$
Write $L_j(V; b) := \lambda_{j,1}(V; b)$ for the sector ground eigenvalue on $(r, b)$ and set $L_j(V) := L_j(V; 1)$ for the full annulus. The full-annulus Dirichlet spectrum is the multiset union $\biguplus_{j=0}^\infty \{\lambda_{j,k}(V) : k \ge 1\}$ (adding multiplicities at accidental coincidences), where every eigenvalue in sector $j \ge 1$ enters with angular multiplicity $2$.

Our first theorem establishes a sharp conditional envelope between any two angular momentum sectors at fixed lower-sector ground level, together with strict monotonicity of the free annulus ratios in the outer radius.

```{=latex}
\begin{theorem}[Two-sector conditional fixed-ground envelope and sharp supremum]\label{thm:envelope}
```

Fix $r \in (0, 1)$, let $V \in L^\infty((r, 1))$ satisfy $V \ge 0$ a.e., and let $0 \le n < m$ be integers. There exists a unique effective outer radius $b \in (r, 1]$ such that $L_n(0; b) = L_n(V)$, with $b < 1$ if and only if $V$ is not zero almost everywhere. For this $b$,
$$L_m(V) \le L_m(0; b) \qquad \text{and} \qquad \frac{L_m(V)}{L_n(V)} \le \frac{L_m(0; b)}{L_n(0; b)} \le \frac{L_m(0)}{L_n(0)}. \tag{2}$$
Moreover:

1. Equality in the full-annulus bound $L_m(V)/L_n(V) \le L_m(0)/L_n(0)$ holds if and only if $V = 0$ almost everywhere.
2. Whenever $V \not\equiv 0$ a.e. (so $b < 1$), the strict conditional inequality $L_m(V) < L_m(0; b)$ holds, yet $L_m(0; b)$ is the sharp conditional supremum at every prescribed ground level $L_n(V) > L_n(0)$: for any fixed $b \in (r, 1)$ and $\varepsilon \in (0, b - r)$, choosing $M(\varepsilon) > 0$ so that the outer step barrier $V_{M(\varepsilon), \varepsilon}(x) = M(\varepsilon)\mathbf{1}_{(b-\varepsilon, 1)}(x)$ satisfies $L_n(V_{M(\varepsilon), \varepsilon}) = L_n(0; b)$ yields
$$\lim_{\varepsilon \to 0^+} L_m(V_{M(\varepsilon), \varepsilon}) = L_m(0; b). \tag{3}$$

```{=latex}
\end{theorem}
```

<!-- statement
id: thm.envelope
label: PROVED
-->

In the full two-dimensional Dirichlet spectrum of $H(V)$, a radial barrier near the interior of the annulus can split the $j = 0$ radial ground state into an inner-well and outer-well doublet, driving the second radial eigenvalue $\lambda_{0,2}(V)$ strictly below the first angular eigenvalue $L_1(V)$. Our second theorem shows that the universal ratio ceiling holds unconditionally across all such radial mode crossings.

```{=latex}
\begin{theorem}[Universal $\lambda_2/\lambda_1$ bound across radial mode crossings]\label{thm:ratio}
```

Fix $r \in (0, 1)$ and let $V \in L^\infty((r, 1))$ satisfy $V \ge 0$ a.e. Let $k_{j,1}(r)$ denote the first positive root of $J_j(k r) Y_j(k) - J_j(k) Y_j(k r) = 0$, so that $L_j(0) = k_{j,1}(r)^2$. Then the first two Dirichlet eigenvalues of $H(V) = -\Delta + V(|x|)$ on $A_r$ satisfy
$$\frac{\lambda_2(V)}{\lambda_1(V)} = \frac{\min\bigl(L_1(V),\, \lambda_{0,2}(V)\bigr)}{L_0(V)} \le \frac{L_1(V)}{L_0(V)} \le \frac{L_1(0)}{L_0(0)} = \left(\frac{k_{1,1}(r)}{k_{0,1}(r)}\right)^2, \tag{4}$$
with equality if and only if $V = 0$ almost everywhere. In particular, $L_1(0) < \lambda_{0,2}(0)$ for every $r \in (0, 1)$.

```{=latex}
\end{theorem}
```

<!-- statement
id: thm.ratio
label: PROVED
-->

Our third theorem shows that radiality of the potential is genuinely required: dropping radial symmetry allows a bounded nonnegative potential on $A_r$ to break the radial ceiling $L_1(0)/L_0(0)$ for every inner radius $r \in (0, 1)$.

```{=latex}
\begin{theorem}[Essential role of radiality and non-radial disk-limit breaking]\label{thm:nonradial}
```

For every $r \in (0, 1)$, the free annulus ratio lies strictly below the Ashbaugh-Benguria disk ratio:
$$\frac{L_1(0)}{L_0(0)} < \left(\frac{j_{1,1}}{j_{0,1}}\right)^2 = 2.538733967\dots, \tag{5}$$
where $j_{\nu,1}$ is the first positive zero of the Bessel function $J_\nu$. Consequently, if $D = B_\rho(x_0)$ is any open disk with $\overline{D} \subset A_r$ and $V_M(x) = M \mathbf{1}_{A_r \setminus D}(x)$ for $M > 0$, then the Dirichlet eigenvalues of $-\Delta + V_M$ on $A_r$ satisfy
$$\lim_{M \to \infty} \frac{\lambda_2(V_M)}{\lambda_1(V_M)} = \left(\frac{j_{1,1}}{j_{0,1}}\right)^2 > \frac{L_1(0)}{L_0(0)}. \tag{6}$$
Hence for all sufficiently large $M$, the non-radial nonnegative potential $V_M$ strictly exceeds the radial ceiling $L_1(0)/L_0(0)$.

```{=latex}
\end{theorem}
```

<!-- statement
id: thm.nonradial
label: PROVED
-->

## Relation to earlier work {#sec.related}

For the Dirichlet Laplacian on bounded domains $\Omega \subset \mathbb{R}^d$, Ashbaugh and Benguria [AB92] proved the Payne-Polya-Weinberger conjecture $\lambda_2(\Omega)/\lambda_1(\Omega) \le (j_{d/2,1}/j_{d/2-1,1})^2$ via spherical symmetric rearrangement and Chiti's comparison theorem, giving $(j_{1,1}/j_{0,1})^2$ on planar disks. Benguria and Linde [BL06, Theorem 2.1] extended second-eigenvalue ratio bounds to Dirichlet Schrödinger operators by comparison against a ball under radially increasing potential rearrangement assumptions. Kiwan and El Soufi [EK08, Lemma 2.1] proved the unweighted annulus ordering $L_1(0) < \lambda_{0,2}(0)$ (generalized across dimensions) in their study of spherical obstacle placement. Harrell and Stubbe [HS11] developed general commutator trace identities relating gaps and ratios of eigenvalues.

The setting here differs in two structural respects. First, the domain is a fixed-hole annulus $A_r$ rather than a simply connected ball, and Theorem \ref{thm:nonradial} shows that rearrangement onto a ball gives a strictly larger ceiling than the radial annulus bound $(k_{1,1}(r)/k_{0,1}(r))^2$. Second, $V \ge 0$ is an arbitrary bounded measurable radial potential with no monotonicity or convexity assumption: barriers can concentrate near either rim or split the radial ground well in the interior. Rather than symmetric rearrangement, our proof pairs a one-sign-change weighted Wronskian lemma between two centrifugal terms $n^2/x^2 < m^2/x^2$ with an outer-boundary-cancelling Green pairing and the Rellich-Hadamard identity for the free annulus.

# One-sign-change Wronskian monotonicity {#sec.wronskian}

Throughout this section, let $0 < r < b \le 1$, let $W_0 \in L^\infty((r, b))$ be any real-valued bounded measurable potential, and let $0 \le n < m$ be integers. We establish basic Sturm-Liouville regularity and positivity properties for the sector ground states and then prove the key Wronskian monotonicity lemma.

```{=latex}
\begin{lemma}[Regularity, positivity, and boundary slopes]\label{lem:reg}
```

For each $j \ge 0$, the first eigenvalue $\mu_j := L_j(W_0; b)$ of (1) with potential $W_0$ on $(r, b)$ is simple and strictly positive if $W_0 \ge 0$ a.e., and admits a ground eigenfunction $u_j \in H^2((r, b)) \cap H_0^1((r, b)) \subset C^1([r, b])$ satisfying:

1. $u_j(x) > 0$ for all $x \in (r, b)$, with $u_j(r) = u_j(b) = 0$;
2. $x u_j'(x)$ is absolutely continuous on $[r, b]$ with $(x u_j'(x))' = x\bigl(j^2/x^2 + W_0(x) - \mu_j\bigr) u_j(x)$ almost everywhere;
3. $u_j'(r) > 0$ and $u_j'(b) < 0$.

Furthermore, $\mu_n < \mu_m$ whenever $n < m$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.reg
label: PROVED
-->

*Proof.* Since $0 < r \le x \le b$ and $j^2/x^2 + W_0(x) \in L^\infty((r, b))$, define the shift $C_0 := 1 + \|W_0\|_{L^\infty((r, b))}$. The shifted quadratic form
$$\widetilde{Q}_j[R] := \int_r^b x\Bigl(R'^2 + \Bigl(\frac{j^2}{x^2} + W_0 + C_0\Bigr) R^2\Bigr)\,dx$$
is coercive and equivalent to the squared $H_0^1((r, b))$ norm, so its infimum on the unit sphere $\int_r^b x R^2\,dx = 1$ is attained by a minimizer $u_j \in H_0^1((r, b))$ by weak $H_0^1$ compactness, strong $L^2$ convergence, and weak lower semicontinuity; subtracting $C_0$ gives $\mu_j = \inf_{R \neq 0} Q_j[R]/\int_r^b x R^2\,dx$. When $W_0 \ge 0$ a.e., $Q_j[u_j] > 0$ by Poincaré's inequality, so $\mu_j > 0$. Replacing $u_j$ by $|u_j|$ preserves $Q_j$, so we may take $u_j \ge 0$. In one dimension $u_j \in H_0^1((r, b)) \subset C([r, b])$, so from the weak Euler-Lagrange equation the distributional derivative of $p_j := x u_j' \in L^2((r, b))$ equals $x(j^2/x^2 + W_0 - \mu_j)u_j \in L^\infty((r, b))$. Thus $p_j$ has an absolutely continuous Lipschitz representative in $W^{1,\infty}((r, b))$, and dividing by $x \ge r > 0$ gives $u_j \in W^{2,\infty}((r, b)) \cap H_0^1((r, b)) \subset H^2((r, b)) \cap C^1([r, b])$.

If $u_j(x_0) = 0$ at some interior point $x_0 \in (r, b)$, nonnegativity forces $u_j'(x_0) = 0$; standard Carathéodory uniqueness for the linear first-order system for $(u_j, x u_j')$ then yields $u_j \equiv 0$, a contradiction. Similarly, if $u_j'(r) = 0$ (or $u_j'(b) = 0$), uniqueness from $u_j(r) = u_j'(r) = 0$ forces $u_j \equiv 0$. Since $u_j > 0$ on $(r, b)$ and $u_j(r) = u_j(b) = 0$, we must have $u_j'(r) > 0$ and $u_j'(b) < 0$. Simplicity follows by the same boundary-uniqueness argument applied to a linear combination canceling $u'(r)$. Finally, testing $u_m > 0$ in the Rayleigh quotient for $H_n(W_0; b)$ gives
$$\mu_n \le \frac{Q_n[u_m]}{\int_r^b x u_m^2\,dx} = \mu_m - (m^2 - n^2)\frac{\int_r^b x^{-1} u_m^2\,dx}{\int_r^b x u_m^2\,dx} < \mu_m. \qquad \square$$

```{=latex}
\begin{lemma}[One-sign-change Wronskian monotonicity]\label{lem:wronskian}
```

Let $0 < r < b \le 1$, $0 \le n < m$, $W_0 \in L^\infty((r, b))$, and let $u_n, u_m$ be the positive ground states of Lemma \ref{lem:reg} with eigenvalues $\mu_n < \mu_m$. Define the weighted Wronskian
$$W(x) := x\bigl(u_n(x) u_m'(x) - u_m(x) u_n'(x)\bigr), \qquad x \in [r, b]. \tag{7}$$
Then:

1. $W(x) > 0$ for all $x \in (r, b)$;
2. $x \mapsto u_m(x)/u_n(x)$ is strictly increasing on $(r, b)$;
3. the endpoint slope ratios satisfy
$$\frac{u_m'(r)}{u_n'(r)} < \frac{u_m(x)}{u_n(x)} < \frac{u_m'(b)}{u_n'(b)} \qquad \text{for all } x \in (r, b), \tag{8}$$
and in particular $u_m'(r)/u_n'(r) < u_m'(b)/u_n'(b)$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.wronskian
label: PROVED
-->

*Proof.* By Lemma \ref{lem:reg}, $W \in W^{1,\infty}((r, b)) \subset C([r, b])$ satisfies $W(r) = W(b) = 0$ and, almost everywhere on $(r, b)$,
$$W'(x) = u_n(x)(x u_m'(x))' - u_m(x)(x u_n'(x))' = x u_n(x) u_m(x)\,\phi(x), \tag{9}$$
where $\phi(x) := (m^2 - n^2)/x^2 - (\mu_m - \mu_n)$. Notice that the potential $W_0(x)$ cancels out identically in (9). Since $m^2 - n^2 > 0$, $\phi$ is strictly decreasing and continuous on $[r, b]$.

Fix any $x \in (r, b)$. We split into two cases according to the sign of $\phi(x)$:

- If $\phi(x) \ge 0$, then for every $t \in (r, x)$ we have $\phi(t) > \phi(x) \ge 0$ by strict decrease of $\phi$. Since $t u_n(t) u_m(t) > 0$ on $(r, x)$, (9) implies $W'(t) > 0$ a.e. on $(r, x)$. Because $W$ is absolutely continuous on $[r, x]$, $W(x) = W(r) + \int_r^x W'(t)\,dt > W(r) = 0$.
- If $\phi(x) \le 0$, then for every $t \in (x, b)$ we have $\phi(t) < \phi(x) \le 0$, so $W'(t) < 0$ a.e. on $(x, b)$. Hence $W(x) = W(b) - \int_x^b W'(t)\,dt > W(b) = 0$.

Thus $W(x) > 0$ for all $x \in (r, b)$. On $(r, b)$, $u_m/u_n$ is continuously differentiable with
$$\left(\frac{u_m}{u_n}\right)'(x) = \frac{u_m'(x) u_n(x) - u_m(x) u_n'(x)}{u_n(x)^2} = \frac{W(x)}{x u_n(x)^2} > 0,$$
so $u_m/u_n$ is strictly increasing on $(r, b)$. Since $u_n, u_m \in C^1([r, b])$ vanish at $r$ and $b$ with $u_n'(r) > 0$ and $u_n'(b) < 0$, the difference-quotient limits give
$$\lim_{t \to r^+} \frac{u_m(t)}{u_n(t)} = \lim_{t \to r^+} \frac{u_m(t)/(t - r)}{u_n(t)/(t - r)} = \frac{u_m'(r)}{u_n'(r)}, \qquad \lim_{t \to b^-} \frac{u_m(t)}{u_n(t)} = \frac{u_m'(b)}{u_n'(b)}.$$
For any $x \in (r, b)$, picking $y = (r + x)/2 \in (r, x)$ and $z = (x + b)/2 \in (x, b)$ gives $u_m'(r)/u_n'(r) \le u_m(y)/u_n(y) < u_m(x)/u_n(x) < u_m(z)/u_n(z) \le u_m'(b)/u_n'(b)$, proving (8). $\square$

# Conditional fixed-ground envelope and outer-wall sharpness {#sec.envelope}

We now fix $0 \le n < m$ and a bounded measurable radial potential $V \ge 0$ on $(r, 1)$, and construct the matched unweighted annulus $(r, b)$.

```{=latex}
\begin{lemma}[Existence and uniqueness of matched outer radius]\label{lem:match}
```

For every $j \ge 0$, the free eigenvalue $b \mapsto L_j(0; b)$ is continuous and strictly decreasing on $(r, 1]$, with $\lim_{b \to r^+} L_j(0; b) = +\infty$. Consequently, there exists a unique $b \in (r, 1]$ such that $L_n(0; b) = L_n(V)$. Moreover, $b < 1$ if and only if $V$ is not zero almost everywhere.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.match
label: PROVED
-->

*Proof.* Under the affine map $x = r + a(s - r)$ with $a = (b - r)/(1 - r) \in (0, 1]$, pulling back $R(x)$ to $\widetilde{R}(s) = R(r + a(s - r)) \in H_0^1((r, 1))$ transforms the Rayleigh quotient coefficients $x\,dx$, $x^{-1}\,dx$, and $x\,dx$ into $(x/a)\,ds$, $(a/x)\,ds$, and $a x\,ds$. Near any fixed $b_0 \in (r, 1]$, each transformed coefficient varies uniformly on $[r, 1]$ by a relative factor $1 + O(|b - b_0|)$, which sandwiches the infima $L_j(0; b)$ between $(1 \pm O(|b - b_0|)) L_j(0; b_0)$ and yields continuity of $b \mapsto L_j(0; b)$ (smoothness also follows from Lemma \ref{lem:hadamard}). If $r < b_1 < b_2 \le 1$, extending the positive ground state $z_1$ on $(r, b_1)$ by $0$ on $(b_1, b_2)$ produces a test function with kink at $b_1$ (as $z_1'(b_1) < 0$), which cannot be an eigenfunction of $H_j(0; b_2)$; hence $L_j(0; b_2) < L_j(0; b_1)$. By the 1D Poincaré inequality on $(r, b)$, for any $R \in H_0^1((r, b))$,
$$\int_r^b x R'(x)^2\,dx \ge r \int_r^b R'(x)^2\,dx \ge \frac{r \pi^2}{(b - r)^2} \int_r^b R(x)^2\,dx \ge \frac{r \pi^2}{b(b - r)^2} \int_r^b x R(x)^2\,dx,$$
so $L_j(0; b) \ge \frac{r \pi^2}{b(b - r)^2} \to +\infty$ as $b \to r^+$.

Now $L_n(V) \ge L_n(0; 1)$ because $V \ge 0$ a.e. If $V = 0$ a.e., then $L_n(V) = L_n(0; 1)$ and uniquely $b = 1$. If $V$ is nonzero on a set of positive measure, testing the positive ground state $u_n$ of $H_n(V; 1)$ in the free Rayleigh quotient gives $L_n(0; 1) \le L_n(V) - \int_r^1 x V u_n^2\,dx / \int_r^1 x u_n^2\,dx < L_n(V)$, so the intermediate value theorem and strict monotonicity yield a unique $b \in (r, 1)$ with $L_n(0; b) = L_n(V)$. $\square$

```{=latex}
\begin{proposition}[Conditional fixed-ground envelope]\label{prop:envelope}
```

Let $0 \le n < m$, $V \in L^\infty((r, 1))$ with $V \ge 0$ a.e. and $V \not\equiv 0$, and let $b \in (r, 1)$ be the unique radius satisfying $L_n(0; b) = L_n(V)$. Let $u_j > 0$ be the ground state of $H_j(V; 1)$ on $(r, 1)$ and $z_j > 0$ be the free ground state of $H_j(0; b)$ on $(r, b)$. Set
$$C := \frac{u_m(b)}{u_n(b)} \cdot \frac{z_m'(b)}{z_n'(b)} > 0.$$
Then for all $x \in (r, b)$, $u_m(x) z_m(x) < C u_n(x) z_n(x)$, and strictly
$$L_m(V) < L_m(0; b). \tag{10}$$

```{=latex}
\end{proposition}
```

<!-- statement
id: prop.envelope
label: PROVED
-->

*Proof.* First note that $u_n(b), u_m(b) > 0$ (since $b \in (r, 1)$ is interior to $(r, 1)$) and $z_n'(b), z_m'(b) < 0$ by Lemma \ref{lem:reg}, so $C > 0$. For each $j \in \{n, m\}$, integrating by parts on $[r, b]$ using $u_j(r) = z_j(r) = z_j(b) = 0$ gives
$$\begin{aligned}
\bigl(L_j(V) - L_j(0; b)\bigr) \int_r^b x u_j(x) z_j(x)\,dx
&= \int_r^b \bigl(-(x u_j')' z_j + u_j(x z_j')' + x V u_j z_j\bigr)\,dx \\
&= \int_r^b x V(x) u_j(x) z_j(x)\,dx + \bigl[-x u_j' z_j + x u_j z_j'\bigr]_r^b \\
&= \int_r^b x V(x) u_j(x) z_j(x)\,dx + b u_j(b) z_j'(b).
\end{aligned} \tag{11}$$
Setting $j = n$ and using $L_n(V) = L_n(0; b)$ yields
$$\int_r^b x V(x) u_n(x) z_n(x)\,dx + b u_n(b) z_n'(b) = 0. \tag{12}$$
Because $b u_n(b) z_n'(b) < 0$, (12) forces $\int_r^b x V u_n z_n\,dx = -b u_n(b) z_n'(b) > 0$, so $V > 0$ on a subset of $(r, b)$ of positive Lebesgue measure.

Multiplying (12) by $C = (u_m(b)/u_n(b))(z_m'(b)/z_n'(b))$ cancels the boundary term at $x = b$ identically:
$$C b u_n(b) z_n'(b) = b u_m(b) z_m'(b).$$
Subtracting $C$ times (12) from (11) at $j = m$ gives
$$\bigl(L_m(V) - L_m(0; b)\bigr) \int_r^b x u_m z_m\,dx = \int_r^b x V(x)\bigl(u_m z_m - C u_n z_n\bigr)\,dx. \tag{13}$$
Now apply Lemma \ref{lem:wronskian} twice:

1. On $(r, 1)$ with potential $V$, $u_m/u_n$ is strictly increasing on $(r, 1)$, so for every $x \in (r, b) \subset (r, 1)$, $u_m(x)/u_n(x) < u_m(b)/u_n(b)$.
2. On $(r, b)$ with potential $0$, (8) gives $z_m(x)/z_n(x) < z_m'(b)/z_n'(b)$ for every $x \in (r, b)$.

Multiplying these two strict positive inequalities yields
$$\frac{u_m(x) z_m(x)}{u_n(x) z_n(x)} < C \implies u_m(x) z_m(x) - C u_n(x) z_n(x) < 0 \qquad \text{for all } x \in (r, b). \tag{14}$$
Since $V \ge 0$ a.e., $V > 0$ on a set of positive measure in $(r, b)$, and $x > 0$, the integrand in (13) is nonpositive a.e. and strictly negative on a set of positive measure. As $\int_r^b x u_m z_m\,dx > 0$, we conclude $L_m(V) < L_m(0; b)$. $\square$

Figure \ref{fig:wronskian} illustrates Lemma \ref{lem:wronskian} (`sectorRatio_mono`) and the negative Green pairing kernel (14) (`fixedGround_outerWall`) for an inner step potential at $r = 0.25$.

![Monotonicity and Green comparison kernel for $V(x) = 40\,\mathbf{1}_{x < 0.5}$ at $r = 0.25$ ($b = 0.90108$ at $N = 200$ grid, $0.89901$ at $N = 150$). (a) Both $u_1/u_0$ on $(r, 1)$ and $z_1/z_0$ on $(r, b)$ increase strictly. (b) The pairing kernel $u_1 z_1 - C u_0 z_0$ remains strictly negative throughout $(r, b)$.](figures/fig3_wronskian_and_green_kernel.png){#fig:wronskian width=95%}

<!-- audio-description
Figure 3 has two side-by-side panels. Panel (a) plots u_1(x)/u_0(x) (solid orange) on (0.25, 1.0) and z_1(x)/z_0(x) (dashed blue) on (0.25, b) with b = 0.899 marked by a vertical dotted line; both curves rise smoothly and monotonically. Panel (b) plots u_1 z_1 - C u_0 z_0 across (0.25, b) as a solid orange curve staying strictly below zero with translucent orange shading up to the dotted zero line.
-->

Next we prove that the strict conditional bound (10) cannot be improved at any fixed ground level $L_n(V) > L_n(0)$.

```{=latex}
\begin{proposition}[Sharpness via outer step barriers]\label{prop:sharp}
```

Fix $b \in (r, 1)$ and $0 \le n < m$. For each $\varepsilon \in (0, b - r)$, there exists a unique barrier height $M(\varepsilon) > 0$ such that $V_{M(\varepsilon), \varepsilon} := M(\varepsilon)\mathbf{1}_{(b-\varepsilon, 1)}$ satisfies $L_n(V_{M(\varepsilon), \varepsilon}) = L_n(0; b)$. Moreover, $\lim_{\varepsilon \to 0^+} M(\varepsilon) = +\infty$, and
$$\lim_{\varepsilon \to 0^+} L_m(V_{M(\varepsilon), \varepsilon}) = L_m(0; b). \tag{15}$$

```{=latex}
\end{proposition}
```

<!-- statement
id: prop.sharp
label: PROVED
-->

*Proof of Proposition \ref{prop:sharp}.* Fix $\varepsilon \in (0, b - r)$ and consider $g_\varepsilon(M) := L_n(M\mathbf{1}_{(b-\varepsilon, 1)})$ for $M \ge 0$. Since $M \mathbf{1}_{(b-\varepsilon, 1)}$ enters the unit-$L^2(x\,dx)$ Rayleigh quotient with weight $\int_{b-\varepsilon}^1 x R^2\,dx \in (0, 1)$, $g_\varepsilon$ is 1-Lipschitz (hence continuous) and strictly increasing on $[0, \infty)$ (testing the minimizer at $M_2$ in the quotient for $M_1 < M_2$ gives $g_\varepsilon(M_1) < g_\varepsilon(M_2)$ because $R_{M_2} > 0$ on $(b-\varepsilon, 1)$), with $g_\varepsilon(0) = L_n(0; 1) < L_n(0; b)$. For every $M \ge 0$, extending the ground state of $H_n(0; b - \varepsilon)$ by zero on $[b - \varepsilon, 1]$ shows $g_\varepsilon(M) \le L_n(0; b - \varepsilon)$. Letting $R_M$ be the unit-$L^2(x\,dx)$ ground state for $M\mathbf{1}_{(b-\varepsilon, 1)}$, we have $\int_r^1 x R_M'^2\,dx \le L_n(0; b - \varepsilon)$ and $M \int_{b-\varepsilon}^1 x R_M^2\,dx \le L_n(0; b - \varepsilon)$. By Rellich-Kondrachov compactness on $H_0^1((r, 1))$, as $M \to \infty$ a subsequence of $R_M$ converges weakly in $H_0^1((r, 1))$ and strongly in $L^2((r, 1))$ to $R_\infty \in H_0^1((r, 1))$ with $\int_r^1 x R_\infty^2\,dx = 1$ and $R_\infty = 0$ a.e. on $(b - \varepsilon, 1)$, so $R_\infty \in H_0^1((r, b - \varepsilon))$. Weak lower semicontinuity yields $\lim_{M \to \infty} g_\varepsilon(M) = L_n(0; b - \varepsilon) > L_n(0; b)$. Thus there exists a unique $M(\varepsilon) > 0$ with $g_\varepsilon(M(\varepsilon)) = L_n(0; b)$.

We claim $M(\varepsilon) \to +\infty$ as $\varepsilon \to 0^+$. Otherwise, a sequence $\varepsilon_k \to 0^+$ would satisfy $M(\varepsilon_k) \le M_0$; passing to a convergent subsequence $M(\varepsilon_{k_j}) \to M_\infty < \infty$, the potentials $M(\varepsilon_{k_j})\mathbf{1}_{(b-\varepsilon_{k_j}, 1)}$ converge boundedly a.e. to $M_\infty \mathbf{1}_{(b, 1)}$. Testing a fixed minimizer $R_*$ of $L_n(M_\infty \mathbf{1}_{(b, 1)})$ and applying dominated convergence gives $\limsup_{j\to\infty} L_n(V_{M(\varepsilon_{k_j}), \varepsilon_{k_j}}) \le L_n(M_\infty \mathbf{1}_{(b, 1)})$, while compactness of normalized minimizers and strong $L^2$ convergence (yielding $L^1$ convergence of $R^2$) give the reverse $\liminf$ inequality; hence $L_n(0; b) = L_n(M_\infty \mathbf{1}_{(b, 1)})$. However, testing the zero-extended free ground state $z_n \mathbf{1}_{(r, b)} \in H_0^1((r, 1))$ in the Rayleigh quotient of $M_\infty \mathbf{1}_{(b, 1)}$ gives $L_n(0; b)$, and since $z_n'(b) < 0$ prevents $z_n \mathbf{1}_{(r, b)}$ from being an eigenfunction on $(r, 1)$, we have $L_n(M_\infty \mathbf{1}_{(b, 1)}) < L_n(0; b)$, a contradiction.

Finally, since $V_{M(\varepsilon), \varepsilon}(x) \ge M(\varepsilon)\mathbf{1}_{(b, 1)}(x)$ pointwise on $(r, 1)$, Rayleigh-quotient monotonicity combined with Proposition \ref{prop:envelope} gives
$$L_m\bigl(M(\varepsilon)\mathbf{1}_{(b, 1)}\bigr) \le L_m(V_{M(\varepsilon), \varepsilon}) < L_m(0; b).$$
Applying the same $H_0^1((r, 1))$ compactness argument on $(b, 1)$ as $M(\varepsilon) \to \infty$ gives $\lim_{\varepsilon \to 0^+} L_m(M(\varepsilon)\mathbf{1}_{(b, 1)}) = L_m(0; b)$, whence $\lim_{\varepsilon \to 0^+} L_m(V_{M(\varepsilon), \varepsilon}) = L_m(0; b)$. $\square$

# Rellich identity and free ratio monotonicity {#sec.rellich}

We now show that the free sector ratio $L_m(0; b)/L_n(0; b)$ increases strictly with $b \in (r, 1]$ using the Rellich boundary identity and the Hadamard variation formula.

```{=latex}
\begin{lemma}[Rellich identity]\label{lem:rellich}
```

For $b \in (r, 1]$ and $j \ge 0$, let $z_j > 0$ be the normalized free ground state of $H_j(0; b)$ with $\int_r^b x z_j(x)^2\,dx = 1$, and set
$$A_j(b) := r^2 z_j'(r)^2 > 0, \qquad B_j(b) := b^2 z_j'(b)^2 > 0.$$
Then
$$B_j(b) - A_j(b) = 2 L_j(0; b). \tag{16}$$

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.rellich
label: PROVED
-->

*Proof of Lemma \ref{lem:rellich}.* Multiplying $-(x z_j')' + (j^2/x) z_j = L_j(0; b) x z_j$ by $x z_j'$ gives
$$-(x z_j')(x z_j')' + j^2 z_j z_j' = L_j(0; b) x^2 z_j z_j'.$$
Integrating from $r$ to $b$, using $z_j(r) = z_j(b) = 0$, the centrifugal term $\int_r^b j^2 z_j z_j'\,dx = \frac{j^2}{2}[z_j^2]_r^b$ vanishes identically, while the left-hand side integrates to $-\frac{1}{2}(B_j(b) - A_j(b))$ and the right-hand side integrates by parts to
$$L_j(0; b)\left(\left[\frac{1}{2} x^2 z_j^2\right]_r^b - \int_r^b x z_j^2\,dx\right) = -L_j(0; b).$$
Equating both sides yields $B_j(b) - A_j(b) = 2 L_j(0; b)$. $\square$

```{=latex}
\begin{lemma}[Hadamard outer-radius derivative]\label{lem:hadamard}
```

For each $j \ge 0$, $b \mapsto L_j(0; b)$ is continuously differentiable on $(r, 1]$ with derivative
$$\frac{d}{db} L_j(0; b) = -\frac{B_j(b)}{b} = -\frac{b z_j'(b)^2}{\int_r^b x z_j(x)^2\,dx}. \tag{17}$$

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.hadamard
label: PROVED
-->

*Proof.* For $k > 0$, let $F(x, k)$ be the unique regular shooting solution on $[r, 1]$ of $-(x F_x)_x + (j^2/x) F = k^2 x F$ with fixed initial data $F(r, k) = 0$ and $F_x(r, k) = 1$, which is real-analytic in $(x, k)$ (specifically, $F(x, k)$ is a linear combination of Bessel functions $J_j(k x), Y_j(k x)$ with Wronskian normalized at $x = r$). At any zero $F(b, k) = 0$, differentiating the ODE with respect to $k$ and integrating by parts against $F$ over $[r, b]$ using $F_k(r, k) = 0$ gives
$$b F_x(b, k) F_k(b, k) = 2 k \int_r^b x F(x, k)^2\,dx > 0,$$
so $F_k(b, k) \neq 0$ and $F_x(b, k) \neq 0$. By the implicit function theorem, the first root $k(b) = \sqrt{L_j(0; b)}$ and $L_j(0; b) = k(b)^2$ are $C^\infty$ on $(r, 1]$ (extending analytically across $b = 1$). Now normalize $z_j(x; b) := F(x, k(b)) / \bigl(\int_r^b t F(t, k(b))^2\,dt\bigr)^{1/2}$ so that $\int_r^b x z_j(x; b)^2\,dx = 1$, which is also $C^\infty$ in $(x, b)$. Differentiating $-(x z_j')' + (j^2/x) z_j = L_j x z_j$ with respect to $b$ (writing $\dot{f} = \partial_b f$) gives $-(x \dot{z}_j')' + (j^2/x - L_j x)\dot{z}_j = \dot{L}_j x z_j$. Multiplying by $z_j$ and integrating over $[r, b]$ using $z_j(r) = z_j(b) = 0$ and $\dot{z}_j(r) = 0$ yields
$$\dot{L}_j \int_r^b x z_j^2\,dx = \bigl[x z_j' \dot{z}_j - x \dot{z}_j' z_j\bigr]_r^b = b z_j'(b) \dot{z}_j(b).$$
Differentiating $z_j(b; b) = 0$ gives $\dot{z}_j(b) + z_j'(b) = 0$, so $\dot{L}_j = -b z_j'(b)^2 = -B_j(b)/b$. $\square$

```{=latex}
\begin{proposition}[Strict monotonicity of free sector ratios]\label{prop:free_mono}
```

For every $r \in (0, 1)$ and every pair of integers $0 \le n < m$,
$$\frac{B_m(b)}{L_m(0; b)} < \frac{B_n(b)}{L_n(0; b)} \qquad \text{and} \qquad \frac{d}{db}\left(\frac{L_m(0; b)}{L_n(0; b)}\right) > 0 \qquad \text{for all } b \in (r, 1]. \tag{18}$$
Consequently, $b \mapsto L_m(0; b)/L_n(0; b)$ is strictly increasing on $(r, 1]$.

```{=latex}
\end{proposition}
```

<!-- statement
id: prop.free_mono
label: PROVED
-->

*Proof.* Fix $b \in (r, 1]$. Applying Lemma \ref{lem:wronskian} to the normalized free ground states $z_n, z_m$ on $(r, b)$ gives $0 < z_m'(r)/z_n'(r) < z_m'(b)/z_n'(b)$. Squaring and multiplying by $(r/r)^2$ on the left and $(b/b)^2$ on the right yields
$$\frac{A_m(b)}{A_n(b)} < \frac{B_m(b)}{B_n(b)} \implies A_m(b) B_n(b) < B_m(b) A_n(b).$$
Substituting $A_j(b) = B_j(b) - 2 L_j(0; b)$ from Lemma \ref{lem:rellich} gives
$$\bigl(B_m(b) - 2 L_m(0; b)\bigr) B_n(b) < B_m(b) \bigl(B_n(b) - 2 L_n(0; b)\bigr),$$
which simplifies to $B_m(b) L_n(0; b) < B_n(b) L_m(0; b)$, i.e., $B_m(b)/L_m(0; b) < B_n(b)/L_n(0; b)$. Using Lemma \ref{lem:hadamard},
$$\frac{d}{db}\left(\frac{L_m(0; b)}{L_n(0; b)}\right) = \frac{L_m'(b) L_n(b) - L_m(b) L_n'(b)}{L_n(b)^2} = \frac{L_m(0; b)}{b L_n(0; b)}\left(\frac{B_n(b)}{L_n(0; b)} - \frac{B_m(b)}{L_m(0; b)}\right) > 0,$$
so $b \mapsto L_m(0; b)/L_n(0; b)$ is strictly increasing on $(r, 1]$. $\square$

*Proof of Theorem \ref{thm:envelope}.* Lemma \ref{lem:match} provides the unique $b \in (r, 1]$ with $L_n(0; b) = L_n(V)$. If $V = 0$ a.e., then $b = 1$ and equality holds throughout (2). If $V \not\equiv 0$, then $b \in (r, 1)$ by Lemma \ref{lem:match}; Proposition \ref{prop:envelope} yields $L_m(V) < L_m(0; b)$ strictly, and Proposition \ref{prop:free_mono} yields $L_m(0; b)/L_n(0; b) < L_m(0)/L_n(0)$ strictly, giving
$$\frac{L_m(V)}{L_n(V)} < \frac{L_m(0; b)}{L_n(0; b)} < \frac{L_m(0)}{L_n(0)}.$$
Sharpness (3) is Proposition \ref{prop:sharp}. $\square$

Figure \ref{fig:envelope} confirms both panels of Theorem \ref{thm:envelope} numerically at $r = 0.25$ (`freeRatio_strictMono` for Proposition \ref{prop:free_mono}): adversarial potentials lie strictly below the free envelope curves $L_m(0; b)/L_0(0; b)$, while outer step barriers approach $L_1(0; b)$ as $\varepsilon \to 0^+$.

![Conditional envelope and outer-wall sharpness at $r = 0.25$. (a) Free ratio curves $L_1(0; b)/L_0(0; b)$ and $L_2(0; b)/L_0(0; b)$ increase strictly in $b$, bounding four test potentials (`inner_step`, `mid_bump`, `linear_up`, `double_well`) at their matched radius $b$. (b) On a uniform $N = 240$ grid at $b = 0.65$, outer step walls $V_{M,\varepsilon}$ on $(b - \varepsilon, 1)$ close the gap $L_1(0; b) - L_1(V_{M,\varepsilon})$ to $2.4 \times 10^{-4}$ by $\varepsilon = 0.012$.](figures/fig1_free_envelope_and_rellich.png){#fig:envelope width=95%}

<!-- audio-description
Figure 1 has two panels. Panel (a) shows solid blue and dashed green curves rising with matched outer radius b from 0.35 to 1.0, with orange and purple markers for four test potentials sitting strictly beneath the corresponding curves. Panel (b) is a log-log plot showing the gap L_1(0; b) - L_1(V_{M,eps}) decreasing linearly on log-log axes as overhang width eps shrinks from 0.12 down to 0.012.
-->

These numerical experiments reinforce the two structural ingredients of Theorem \ref{thm:envelope}: every bounded potential $V \not\equiv 0$ stays strictly inside the shrunk-radius envelope, while thin outer barriers saturate it at every ground level.

# Universal ratio bound across crossings and non-radial breaking {#sec.crossings}

We now prove Theorems \ref{thm:ratio} and \ref{thm:nonradial}. First we show that at $V = 0$, the first angular $j = 1$ mode always precedes the second radial $j = 0$ mode.

```{=latex}
\begin{lemma}[Free mode ordering $L_1(0) < \lambda_{0,2}(0)$]\label{lem:mode_order}
```

For every $r \in (0, 1)$, $L_1(0) < \lambda_{0,2}(0)$, and therefore $\lambda_2(0) = L_1(0)$ with multiplicity $2$.

```{=latex}
\end{lemma}
```

<!-- statement
id: lem.mode_order
label: PROVED
-->

*Proof of Lemma \ref{lem:mode_order}.* Following Kiwan and El Soufi [EK08, Lemma 2.1], let $R_{0,2} \in C^\infty([r, 1])$ be a second Dirichlet eigenfunction of $H_0(0; 1)$ on $(r, 1)$ with eigenvalue $\lambda_{0,2}(0)$. By Sturm's oscillation theorem, $R_{0,2}$ has exactly one interior zero $x_0 \in (r, 1)$, with $R_{0,2}(r) = R_{0,2}(x_0) = R_{0,2}(1) = 0$. Differentiating the $j = 0$ free radial equation $-R_{0,2}'' - \frac{1}{x} R_{0,2}' = \lambda_{0,2}(0) R_{0,2}$ gives
$$-\bigl(R_{0,2}'\bigr)'' - \frac{1}{x}\bigl(R_{0,2}'\bigr)' + \frac{1}{x^2} R_{0,2}' = \lambda_{0,2}(0) R_{0,2}',$$
so $w := R_{0,2}'$ is a nontrivial smooth solution of the $j = 1$ radial equation on $(r, 1)$ with spectral parameter $\lambda_{0,2}(0)$ (uniqueness rules out $w \equiv 0$ on any subinterval). By Rolle's theorem applied on $[r, x_0]$ and $[x_0, 1]$, there exist $a_1 \in (r, x_0)$ and $a_2 \in (x_0, 1)$ such that $w(a_1) = w(a_2) = 0$. Thus $\lambda_{0,2}(0)$ is a Dirichlet eigenvalue of $H_1(0)$ restricted to the proper subinterval $(a_1, a_2) \subsetneq (r, 1)$, whence $L_1(0; a_1, a_2) \le \lambda_{0,2}(0)$. By strict domain monotonicity on $(a_1, a_2) \subsetneq (r, 1)$, $L_1(0) < L_1(0; a_1, a_2) \le \lambda_{0,2}(0)$. Since $L_j(0) > L_1(0)$ for all $j \ge 2$ and $\lambda_{j,k}(0) > L_j(0)$ for $k \ge 2$, $\lambda_2(0) = \min(L_1(0), \lambda_{0,2}(0)) = L_1(0)$. $\square$

*Proof of Theorem \ref{thm:ratio}.* For any bounded measurable $V \ge 0$, Lemma \ref{lem:reg} gives $L_0(V) < L_j(V) < \lambda_{j,k}(V)$ for all $j \ge 1, k \ge 2$, while $\lambda_{0,1}(V) = L_0(V) < \lambda_{0,2}(V)$. Hence $\lambda_1(V) = L_0(V)$ and
$$\lambda_2(V) = \min\bigl(L_1(V),\, \lambda_{0,2}(V)\bigr) \le L_1(V).$$
Applying Theorem \ref{thm:envelope} with $(n, m) = (0, 1)$ gives
$$\frac{\lambda_2(V)}{\lambda_1(V)} \le \frac{L_1(V)}{L_0(V)} \le \frac{L_1(0; b)}{L_0(0; b)} \le \frac{L_1(0)}{L_0(0)} = \left(\frac{k_{1,1}(r)}{k_{0,1}(r)}\right)^2.$$
If $V = 0$ a.e., Lemma \ref{lem:mode_order} gives $\lambda_2(0) = L_1(0)$ and equality holds; if $V \not\equiv 0$, Theorem \ref{thm:envelope} makes $L_1(V)/L_0(V) < L_1(0)/L_0(0)$ strict. The Bessel determinant $J_j(k r) Y_j(k) - J_j(k) Y_j(k r) = 0$ is the exact free Dirichlet quantization condition of (1) at $b = 1$. $\square$

*Proof of Theorem \ref{thm:nonradial}.* Define $Q(r) := L_1(0; r, 1)/L_0(0; r, 1)$ for $r \in (0, 1)$, where we temporarily display both endpoints of $(r, 1)$. For $0 < r_1 < r_2 < 1$, set $b = r_1/r_2 \in (r_1, 1)$. Under the scaling $x \mapsto b x$, the annulus $A_{r_2}$ maps onto $\{x \in \mathbb{R}^2 : r_1 < |x| < b\}$ and eigenvalues scale by $b^{-2}$, so $Q(r_2) = L_1(0; r_1, b)/L_0(0; r_1, b)$. By Proposition \ref{prop:free_mono} applied on $(r_1, 1)$, $Q(r_2) < L_1(0; r_1, 1)/L_0(0; r_1, 1) = Q(r_1)$, so $Q$ is strictly decreasing on $(0, 1)$.

Next, for each $j \in \{0, 1\}$, we verify $\lim_{r \to 0^+} L_j(0; r, 1) = j_{j,1}^2 = \lambda_{j,1}(B_1)$, where $B_1$ is the unit disk. Domain monotonicity gives $L_j(0; r, 1) \ge \lambda_{j,1}(B_1)$ for every $r \in (0, 1)$. Conversely, let $\psi_j \in C^\infty(\overline{B_1})$ be a disk eigenfunction for $\lambda_{j,1}(B_1)$ in angular sector $j$, and for small $r \in (0, 1)$ set $\varepsilon(r) = |\ln r|^{-1/2} \to 0^+$ and define the radial logarithmic cutoff $\chi_r(x) = 0$ for $|x| \le r$, $\chi_r(x) = \ln(|x|/r)/\ln(\varepsilon(r)/r)$ for $r < |x| < \varepsilon(r)$, and $\chi_r(x) = 1$ for $|x| \ge \varepsilon(r)$. Notice that $\chi_r \psi_j \in H_0^1(A_r)$ lies in $\mathcal{H}_j$. Expanding $\int_{A_r} |\nabla(\chi_r \psi_j)|^2\,dx$ splits into $\int_{B_1 \setminus B_{\varepsilon}} |\nabla \psi_j|^2\,dx \to \lambda_{j,1}(B_1)$, the residual gradient integral over $B_{\varepsilon(r)} \setminus B_r$ bounded via $\int |\nabla \chi_r|^2 = 2\pi / \ln(\varepsilon(r)/r) \to 0$, and cross terms vanishing by Cauchy-Schwarz as $|B_{\varepsilon(r)}| \to 0$. Thus $\limsup_{r \to 0^+} L_j(0; r, 1) \le j_{j,1}^2$, giving $\lim_{r \to 0^+} Q(r) = (j_{1,1}/j_{0,1})^2$. Because $Q$ is strictly decreasing on $(0, 1)$, we conclude $Q(r) < (j_{1,1}/j_{0,1})^2$ for every $r \in (0, 1)$, proving (5).

Finally, fix $r \in (0, 1)$, let $D = B_\rho(x_0)$ with $\overline{D} \subset A_r$, and set $V_M = M \mathbf{1}_{A_r \setminus D}$. For each $k \in \{1, 2\}$, let $E_k \subset H_0^1(D)$ be the $k$-dimensional span of the first $k$ orthonormal Dirichlet eigenfunctions of $-\Delta$ on $D$. Extending elements of $E_k$ by zero to $A_r$ gives a $k$-dimensional subspace of $H_0^1(A_r)$ on which $V_M \equiv 0$, so the Courant-Fischer min-max principle yields $\lambda_k(-\Delta + V_M; A_r) \le \lambda_k(-\Delta; D)$ for every $M \ge 0$, and $M \mapsto \lambda_k(-\Delta + V_M; A_r)$ is nondecreasing. Let $\{\psi_{M,1}, \psi_{M,2}\}$ be orthonormal Dirichlet eigenfunctions for $-\Delta + V_M$ on $A_r$. Their energy bounds $\int_{A_r} |\nabla \psi_{M,m}|^2\,dx \le \lambda_2(D)$ and $M \int_{A_r \setminus D} |\psi_{M,m}|^2\,dx \le \lambda_2(D)$ guarantee, along a subsequence $M_\nu \to \infty$, weak $H_0^1(A_r)$ and strong $L^2(A_r)$ convergence $\psi_{M_\nu, m} \to \psi_{\infty, m}$ ($m = 1, 2$) to an orthonormal pair in $L^2(A_r)$ vanishing a.e. on $A_r \setminus D$. Since $\partial D$ is smooth, $\psi_{\infty, m}|_D \in H_0^1(D)$. For any unit vector $c = (c_1, c_2) \in \mathbb{R}^2$, weak lower semicontinuity and pre-limit spectral orthogonality give
$$\int_D \Bigl|\nabla \sum_{m=1}^k c_m \psi_{\infty, m}\Bigr|^2\,dx \le \liminf_{\nu \to \infty} \sum_{m=1}^k c_m^2 \lambda_m(-\Delta + V_{M_\nu}; A_r) \le \lim_{M \to \infty} \lambda_k(-\Delta + V_M; A_r).$$
Applying the min-max principle on $H_0^1(D)$ to $\mathrm{span}(\psi_{\infty, 1}, \dots, \psi_{\infty, k})$ yields $\lambda_k(-\Delta; D) \le \lim_{M \to \infty} \lambda_k(-\Delta + V_M; A_r)$, whence $\lim_{M \to \infty} \lambda_k(-\Delta + V_M; A_r) = \lambda_k(-\Delta; D)$ for $k = 1, 2$. By translation and scaling invariance of the disk, $\lambda_2(-\Delta; D)/\lambda_1(-\Delta; D) = (j_{1,1}/j_{0,1})^2$, proving (6).

\begin{remark}[Necessity of $V \ge 0$]\label{rem:neg_v}
Nonnegativity $V \ge 0$ is likewise essential: a constant negative shift $V \equiv -c$ with $0 < c < L_0(0)$ lowers both $L_0$ and $L_1$ equally, strictly increasing $(L_1(0) - c)/(L_0(0) - c) > L_1(0)/L_0(0)$. Even for a localized negative well $V_t = -t \mathbf{1}_I$ on a short interval $I = (r, r + \delta)$, differentiating the simple sector eigenvalues at $t = 0$ gives $\frac{d}{dt}(L_1(V_t)/L_0(V_t))\big|_{t=0} = (L_1(0)\int_I x z_0^2 - L_0(0)\int_I x z_1^2)/L_0(0)^2 > 0$ because $z_1/z_0$ increases strictly and starts below $1$ by unit normalization, so small negative inner wells already exceed $L_1(0)/L_0(0)$.
\end{remark}

Figure \ref{fig:crossing} displays both phenomena: panel (a) tracks the double-well radial barrier $V(x) = M \mathbf{1}_{|x - 0.625| < 0.08}$ at $r = 0.25$ across its mode crossing ($\lambda_{0,2}(V) < L_1(V)$ for $M \gtrsim 550$), while panel (b) plots the strict gap between $L_1(0)/L_0(0)$ and the disk limit $(j_{1,1}/j_{0,1})^2$.

![Mode crossing and non-radial disk gap. (a) For $V(x) = M \mathbf{1}_{|x - 0.625| < 0.08}$ at $r = 0.25$, $\lambda_{0,2}(V)/L_0(V)$ crosses below $L_1(V)/L_0(V)$ near $M \approx 550$, while $\lambda_2(V)/\lambda_1(V)$ stays strictly below $L_1(0)/L_0(0)$. (b) The free annulus ratio $L_1(0)/L_0(0)$ decreases strictly in $r$ beneath the disk limit $(j_{1,1}/j_{0,1})^2 \approx 2.538734$.](figures/fig2_mode_crossing_and_disk.png){#fig:crossing width=95%}

<!-- audio-description
Figure 2 has two panels. Panel (a) shows lambda_{0,2}(V)/L_0(V) (dashed green) dropping steeply with interior barrier height M and crossing below L_1(V)/L_0(V) (dotted blue) near M = 550, while lambda_2(V)/lambda_1(V) (solid orange) tracks the minimum and stays well below the horizontal dash-dot ceiling L_1(0)/L_0(0) = 1.178. Panel (b) shows L_1(0)/L_0(0) (solid blue) decreasing monotonically with inner radius r strictly below the horizontal dashed orange disk limit 2.539.
-->

In both panels, the radial ceiling holds across the entire interior-barrier crossing regime while falling strictly below the Ashbaugh-Benguria disk limit whenever $r > 0$.

# Formal verification and certified numerics {#sec.verification}

## Lean 4 formalization {#sec.lean}

The comparison core is formalized in Lean 4 (`leanprover/lean4:v4.36.0`, Mathlib `v4.36.0`) in `lean/AnnulusTwoSector/Comparison.lean`, with a compact 104-line statement-audit interface in `lean/Challenge.lean` (which uses `sorry` stubs matched against the compiled library via `lean-challenge-check`) and an axiom-receipt check in `lean/AxiomsCheck.lean`. The proof library establishes:

1. `AnnulusTwoSector.sectorRatio_mono` (Lemma \ref{lem:wronskian}): proves $W > 0$ on $(r, b)$ by case splitting on $\phi(x)$ and derivative monotonicity on $[r, x]$ and $[x, b]$, strict monotonicity of $u_m/u_n$ on $(r, b)$, and endpoint slope inequalities via `Tendsto` along the right and left `nhdsWithin` filters at $r$ and $b$, taking ODE derivative and endpoint hypotheses as inputs.
2. `AnnulusTwoSector.fixedGround_outerWall` (Proposition \ref{prop:envelope}): proves the pointwise product inequality $u_m z_m < C u_n z_n$ on $(r, b)$, exact outer-boundary cancellation $C b u_n(b) z_n'(b) = b u_m(b) z_m'(b)$, and `L_mV <= L_m0` from the quotient bounds and Green identities.
3. `AnnulusTwoSector.freeRatio_strictMono` (Proposition \ref{prop:free_mono}): proves $B_m/L_m < B_n/L_n$, strict positivity of $\frac{d}{db}(L_m/L_n)$, and `StrictMonoOn (fun b => L_m b / L_n b) (Set.Ioc r 1)` from Rellich and Hadamard hypotheses.
4. `AnnulusTwoSector.annulus_ratio_chain` (Theorem \ref{thm:ratio}): proves the scalar transitivity chain combining `L_nV = L_n0b`, `L_mV <= L_m0b`, `L_m0b / L_n0b <= L_m01 / L_n01`, and `lam2V <= L_mV`.

The proof module `AnnulusTwoSector.Comparison` builds with zero `sorry`, zero `native_decide`, zero custom axioms (strictly `[propext, Classical.choice, Quot.sound]`), and passes the external `leanchecker` kernel audit (`results/lean_build.txt`). Regular Sturm-Liouville existence, positivity, Green's identity, Rellich's identity, the Hadamard derivative, matching-radius existence, strict positive-measure inequality, sharpness, mode selection, and disk-limit breaking are proved analytically in Sections \ref{sec.wronskian}-\ref{sec.crossings}.

## Zero-libm C99 dyadic certifier and 50-digit checks {#sec.c99}

At the benchmark inner radius $r = 1/2$ and outer radii $b \in \{3/4, 1\}$, `code/certify_annulus.c` implements a self-contained ISO C99 interval certifier with zero `<math.h>` and zero floating-point operations. Conjugating (1) by $y(x) = \sqrt{x} R(x)$ produces $-y'' + V_j(x) y = \lambda y$ with $V_j(x) = (j^2 - 1/4)/x^2$. Partitioning $[r, b]$ into $N$ uniform dyadic cells ($N = 128$ for $b = 3/4$, $N = 256$ for $b = 1$), $V_j$ is enclosed on each cell by exact rational endpoint bounds and outward transfer matrices are propagated using 6-limb (192-bit, 96 fractional bits) fixed-point intervals and alternating Taylor partial sums in $q_i h^2$ for $\cos(\sqrt{q_i} h)$ and $\sin(\sqrt{q_i} h)/\sqrt{q_i}$. Table \ref{tab:c99} reports the certified dyadic brackets alongside 50-digit `mpmath` Bessel roots (`code/verify.py`).

| $b$ | $j$ | Rational bracket ($/65536$) | Outward decimal enclosure | 50-digit $L_j(0; b)$ |
|:--|:--|:--|:--|:--|
| $3/4$ | $0$ | $[10306278, 10306549]$ | $[157.26132, 157.26546]$ | $157.263398645600$ |
| $3/4$ | $1$ | $[10476459, 10477272]$ | $[159.85807, 159.87049]$ | $159.864257813557$ |
| $1$ | $0$ | $[2556691, 2556858]$ | $[39.01200, 39.01456]$ | $39.013288499003$ |
| $1$ | $1$ | $[2678369, 2678867]$ | $[40.86866, 40.87627]$ | $40.872453378664$ |

: Certified dyadic eigenvalue intervals at $r = 1/2$ (`code/certify_annulus.c`, `results/certify_c99.txt`) and 50-digit Bessel values (`results/verify.txt`). \label{tab:c99}

Multiplying the rational ratio endpoints via exact 64-bit integer cross-products certifies
$$\left[\frac{L_1(0; 3/4)}{L_0(0; 3/4)}\right] \subset [1.0164856, 1.0165913] < [1.0475235, 1.0477868] \supset \left[\frac{L_1(0; 1)}{L_0(0; 1)}\right],$$
via $10477272 \times 2556858 = 26788896731376 < 2678369 \times 10306278 = 27604015500582$. Disassembly (`objdump -d`) verifies `FMA=0` on `-O0` and `-O2`, `-O0 == -O2 == UBSan+ASan` output is byte-identical across GCC 13.3 (`code/cert_audit_gcc13.txt`) and GCC 15.2 (`code/cert_audit.txt`, matching 64-hex SHA-256 prefix `7ffdefd155090311`), and `--selftest` passes 6/6 valid controls while rejecting 5/5 sabotage mutants.

In addition, `code/verify.py` and `code/boundary_scan.py` verify that all four 50-digit Bessel eigenvalues lie strictly inside the C99 dyadic brackets, check the Rellich identity (16) to maximum residual $6.842 \times 10^{-48}$ at 50-digit working precision, confirm the conditional envelope across all $15$ combinations of $(n, m) \in \{(0, 1), (0, 2), (1, 2)\}$ and five radial potentials, confirm the pointwise negative Green kernel $u_1 z_1 - C u_0 z_0 < 0$ on the finite-difference grid, confirm outer-wall convergence down to gap $6.2 \times 10^{-5}$ at $\varepsilon = 0.01$, verify the double-well mode crossing $\lambda_{0,2}(V) = 94.9666 < L_1(V) = 96.4024$ with $\lambda_2/\lambda_1 = 1.01307 < L_1(0)/L_0(0) = 1.17803$, confirm non-radial breaking ($\lambda_2/\lambda_1 = 2.43783 > 1.17803$ on a 2D interior-disk barrier at $r = 0.25$), and verify failure when $V \ge 0$ is violated by a negative inner well ($L_1/L_0 = 1.30124 > 1.17803$). Note that the finite-difference values in `verify.py` and Figures 1-3 are discretization checks on $N = 150\text{-}280$ radial grids, while exact interval certification is provided by `code/certify_annulus.c`.

# Concluding remarks {#sec.concluding}

We have established a sharp two-sector conditional fixed-ground envelope and universal eigenvalue-ratio bound for the two-dimensional Dirichlet annulus $A_r$ with arbitrary bounded measurable radial potentials $V \ge 0$. Matching the lower-sector ground level $L_n(0; b) = L_n(V)$ on a shrunk unweighted annulus $(r, b)$ cancels the outer boundary term in Green's identity identically, while the one-sign-change weighted Wronskian lemma orders the product kernel uniformly inside $(r, b)$. Combined with the Rellich boundary identity and Hadamard's outer-radius derivative, this proves $L_m(V)/L_n(V) \le L_m(0; b)/L_n(0; b) \le L_m(0)/L_n(0)$ with equality iff $V = 0$ a.e., extends the full-annulus ceiling to $\lambda_2(V)/\lambda_1(V) \le L_1(0)/L_0(0)$ across arbitrary radial mode crossings, and shows via non-radial disk-pocket barriers that radiality is essential for every $r \in (0, 1)$.

Two scope boundaries apply to these results. First, nonnegativity $V \ge 0$ a.e. and radial symmetry $V(x) = V(|x|)$ are both indispensable: negative radial wells near the inner rim and non-radial barriers outside an interior disk each strictly exceed $L_1(0)/L_0(0)$. Second, the proofs address the two-dimensional planar Dirichlet annulus $A_r$ with $0 < r < 1$; Neumann boundary conditions and higher-dimensional spherical shells lie outside the scope of this paper.

# Code and data {#sec.code}

The code and data are archived at https://github.com/mik-tf/annulus-radial-two-sector-conditional-ratio-envelope (DOI: 10.5281/zenodo.25837378).

The Lean 4 formalization (`lean/`), zero-libm C99 dyadic interval certifier (`code/certify_annulus.c`, `code/replay.sh`), pure-Python verification and boundary-scan scripts (`code/verify.py`, `code/boundary_scan.py`), figure generator (`code/make_figures.py`), and archived verification logs (`results/`) accompany this manuscript.

To reproduce all C99, Python, Lean 4, and checksum checks:
```bash
bash code/replay.sh
make lean
make verify-sums
```

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Mark S. Ashbaugh and Rafael D. Benguria, whose universal ball ratio theorem in *A sharp bound for the ratio of the first two eigenvalues of Dirichlet Laplacians and extensions* [AB92] is the starting point of the annular comparison studied here.

# Use of AI {#sec.ai .unnumbered}

ChatGPT (OpenAI), Gemini (Google) and Qwen (Alibaba) were used in December 2026, under the author's direction, for exploratory computation, derivations, formalization, code, checks, figures, literature search and drafting.

# References {#sec.refs .unnumbered}

**[AB92]** M. S. Ashbaugh and R. D. Benguria, *A sharp bound for the ratio of the first two eigenvalues of Dirichlet Laplacians and extensions*, Ann. of Math. **135** (1992), no. 3, 601-628, doi:10.2307/2946578.

**[BL06]** R. D. Benguria and H. Linde, *A Second Eigenvalue Bound for the Dirichlet Schrödinger Operator*, Commun. Math. Phys. **267** (2006), 741-755, doi:10.1007/s00220-006-0041-1, arXiv:math-ph/0511032.

**[EK08]** R. Kiwan and A. El Soufi, *Where to place a spherical obstacle so as to maximize the second Dirichlet eigenvalue*, Commun. Pure Appl. Anal. **7** (2008), 1193-1201, doi:10.3934/cpaa.2008.7.1193, arXiv:0712.2033.

**[HS11]** E. M. Harrell II and J. Stubbe, *Trace identities for commutators, with applications to the distribution of eigenvalues*, Trans. Amer. Math. Soc. **363** (2011), 6385-6405, doi:10.1090/s0002-9947-2011-05252-9.
