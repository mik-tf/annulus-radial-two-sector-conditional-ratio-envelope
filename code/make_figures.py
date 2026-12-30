#!/usr/bin/env python3
"""Generate publication figures (pure NumPy/mpmath/matplotlib, zero scipy)."""
import math
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import mpmath as mp

mp.mp.dps = 25

ROOT = Path(__file__).resolve().parent.parent
FIG_DIR = ROOT / "figures"
INTRO_FIG_DIR = ROOT / "intro" / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)
INTRO_FIG_DIR.mkdir(parents=True, exist_ok=True)

BLUE, ORANGE, GREEN, PURPLE, GREY = "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#555555"
plt.rcParams.update({
    "font.family": "serif",
    "mathtext.fontset": "cm",
    "font.size": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "legend.frameon": False,
    "pdf.fonttype": 42,
})


def save(fig, out_dir, name):
    for ext in ("pdf", "png"):
        meta = {"CreationDate": None} if ext == "pdf" else None
        fig.savefig(out_dir / f"{name}.{ext}", dpi=220, bbox_inches="tight", metadata=meta)
    plt.close(fig)


def bisect_float(fn, lo, hi, tol=1e-11, max_iter=90):
    a, b = float(lo), float(hi)
    fa = fn(a)
    for _ in range(max_iter):
        mid = 0.5 * (a + b)
        if abs(b - a) <= tol:
            return mid
        fmid = fn(mid)
        if fmid == 0.0:
            return mid
        if fa * fmid < 0.0:
            b = mid
        else:
            a, fa = mid, fmid
    return 0.5 * (a + b)


def annulus_fd_eigs(r, b, j, V_fn, N=180, k_count=1):
    h = (b - r) / (N + 1)
    rho = np.linspace(r + h, b - h, N)
    V_grid = V_fn(rho)
    diag = np.empty(N, dtype=float)
    off = np.empty(N - 1, dtype=float)
    for i in range(N):
        rm, rp = rho[i] - 0.5 * h, rho[i] + 0.5 * h
        diag[i] = ((rm + rp) / (h * h) + rho[i] * (j * j / (rho[i] ** 2) + V_grid[i])) / rho[i]
        if i + 1 < N:
            off[i] = (-rp / (h * h)) / math.sqrt(rho[i] * rho[i + 1])
    K = np.diag(diag) + np.diag(off, 1) + np.diag(off, -1)
    evals = np.linalg.eigvalsh(K)
    return evals[:k_count] if k_count > 1 else float(evals[0])


def annulus_fd_eigvec(r, b, j, V_fn, N=180):
    h = (b - r) / (N + 1)
    rho = np.linspace(r + h, b - h, N)
    V_grid = V_fn(rho)
    diag = np.empty(N, dtype=float)
    off = np.empty(N - 1, dtype=float)
    for i in range(N):
        rm, rp = rho[i] - 0.5 * h, rho[i] + 0.5 * h
        diag[i] = ((rm + rp) / (h * h) + rho[i] * (j * j / (rho[i] ** 2) + V_grid[i])) / rho[i]
        if i + 1 < N:
            off[i] = (-rp / (h * h)) / math.sqrt(rho[i] * rho[i + 1])
    K = np.diag(diag) + np.diag(off, 1) + np.diag(off, -1)
    evals, evecs = np.linalg.eigh(K)
    u = evecs[:, 0]
    if u[N // 2] < 0:
        u = -u
    R = u / np.sqrt(rho)
    R /= math.sqrt(float(np.sum(rho * R * R) * h))
    return float(evals[0]), rho, R


def free_k_mp(r_val, b_val, j):
    def f(k):
        return mp.besselj(j, k * r_val) * mp.bessely(j, k * b_val) - mp.besselj(j, k * b_val) * mp.bessely(j, k * r_val)
    base = float(mp.pi / (b_val - r_val))
    lo, hi = max(0.05, 0.3 * base), 2.5 * base + 2.0 * j + 4.0
    grid = np.linspace(lo, hi, 220)
    vp = f(mp.mpf(float(grid[0])))
    for g in grid[1:]:
        vc = f(mp.mpf(float(g)))
        if vp * vc < 0:
            return float(bisect_float(lambda x: float(f(mp.mpf(x))), float(g - (hi - lo) / 399), float(g), tol=1e-13))
        vp = vc
    raise RuntimeError("root not found")


def fig1_envelope():
    r = 0.25
    bs = np.linspace(0.35, 1.0, 28)
    r01 = [annulus_fd_eigs(r, b, 1, lambda x: np.zeros_like(x)) /
           annulus_fd_eigs(r, b, 0, lambda x: np.zeros_like(x)) for b in bs]
    r02 = [annulus_fd_eigs(r, b, 2, lambda x: np.zeros_like(x)) /
           annulus_fd_eigs(r, b, 0, lambda x: np.zeros_like(x)) for b in bs]

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.0, 3.0))
    ax.plot(bs, r01, color=BLUE, lw=1.8, label=r"free $L_1(0;b)/L_0(0;b)$")
    ax.plot(bs, r02, color=GREEN, lw=1.8, ls="--", label=r"free $L_2(0;b)/L_0(0;b)$")
    ax.fill_between(bs, 0.99, r01, color=BLUE, alpha=0.09, lw=0)

    pots = [
        ("inner step", lambda x: np.where(x < 0.5, 40.0, 0.0), "o"),
        ("mid bump", lambda x: 80.0 * np.exp(-((x - 0.6) / 0.08) ** 2), "s"),
        ("linear", lambda x: 50.0 * (x - r), "^"),
        ("double well", lambda x: np.where(np.abs(x - 0.625) < 0.08, 1500.0, 0.0), "D"),
    ]
    for pname, Vfn, mk in pots:
        l0 = annulus_fd_eigs(r, 1.0, 0, Vfn)
        l1 = annulus_fd_eigs(r, 1.0, 1, Vfn)
        l2 = annulus_fd_eigs(r, 1.0, 2, Vfn)
        bm = bisect_float(lambda b: annulus_fd_eigs(r, b, 0, lambda x: np.zeros_like(x)) - l0, 0.30, 1.0)
        ax.plot(bm, l1 / l0, marker=mk, ms=5.5, color=ORANGE, ls="none")
        ax.plot(bm, l2 / l0, marker=mk, ms=5.0, color=PURPLE, ls="none")

    ax.plot([], [], marker="o", ms=5, color=ORANGE, ls="none", label=r"potentials $(0,1)$")
    ax.plot([], [], marker="o", ms=5, color=PURPLE, ls="none", label=r"potentials $(0,2)$")
    ax.set(xlim=(0.35, 1.02), ylim=(0.995, 1.73),
           xlabel=r"matched outer radius $b$ ($L_0(0;b)=L_0(V)$)",
           ylabel=r"sector ratio $L_m/L_0$")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2, fontsize=7.5)
    ax.set_title(r"(a) Conditional envelope ($r=0.25$)", fontsize=9.5)

    # Panel b: outer-wall sharpness at b = 0.65 (consistent N=240 mesh)
    b_tgt = 0.65
    N_wall = 240
    L0_tgt = annulus_fd_eigs(r, b_tgt, 0, lambda x: np.zeros_like(x), N=N_wall)
    L1_tgt = annulus_fd_eigs(r, b_tgt, 1, lambda x: np.zeros_like(x), N=N_wall)
    eps_list = [0.12, 0.08, 0.05, 0.03, 0.02, 0.012]
    gaps = []
    for eps in eps_list:
        M_w = bisect_float(
            lambda M: annulus_fd_eigs(r, 1.0, 0, lambda x: np.where(x >= b_tgt - eps, M, 0.0), N=N_wall) - L0_tgt,
            0.0, 2e6, tol=1e-4
        )
        l1_w = annulus_fd_eigs(r, 1.0, 1, lambda x: np.where(x >= b_tgt - eps, M_w, 0.0), N=N_wall)
        gaps.append(L1_tgt - l1_w)
    bx.loglog(eps_list, gaps, "o-", color=ORANGE, lw=1.6, ms=5)
    bx.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    bx.set_xticks([0.012, 0.02, 0.04, 0.08, 0.12])
    bx.set_xticklabels(["0.012", "0.02", "0.04", "0.08", "0.12"])
    bx.set(ylim=(1e-4, 0.8), xlabel=r"wall overhang width $\varepsilon$", ylabel=r"gap $L_1(0;b)-L_1(V_{M,\varepsilon})$")
    bx.annotate(rf"$\varepsilon=0.012$: gap $={gaps[-1]:.1e}$",
                xy=(eps_list[-1], gaps[-1]), xytext=(0.02, gaps[-1] * 0.55),
                fontsize=8, arrowprops={"arrowstyle": "-", "color": GREY, "lw": 0.8})
    bx.set_title(r"(b) Outer-wall sharpness ($b=0.65$)", fontsize=9.5)
    fig.tight_layout(w_pad=2.0)
    save(fig, FIG_DIR, "fig1_free_envelope_and_rellich")


def fig2_crossing_and_disk():
    r = 0.25
    L0_free = annulus_fd_eigs(r, 1.0, 0, lambda x: np.zeros_like(x))
    L1_free = annulus_fd_eigs(r, 1.0, 1, lambda x: np.zeros_like(x))
    free_rat = L1_free / L0_free

    Ms = np.linspace(0.0, 1500.0, 31)
    r_l1, r_l02, r_lam2 = [], [], []
    for M in Ms:
        Vfn = lambda x, mval=M: np.where(np.abs(x - 0.625) < 0.08, mval, 0.0)
        l0_1, l0_2 = annulus_fd_eigs(r, 1.0, 0, Vfn, k_count=2)
        l1_1 = annulus_fd_eigs(r, 1.0, 1, Vfn)
        r_l1.append(l1_1 / l0_1)
        r_l02.append(l0_2 / l0_1)
        r_lam2.append(min(l1_1, l0_2) / l0_1)

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.0, 3.0))
    ax.plot(Ms, r_l02, color=GREEN, ls="--", lw=1.4, label=r"$\lambda_{0,2}(V)/L_0(V)$")
    ax.plot(Ms, r_l1, color=BLUE, ls=":", lw=1.5, label=r"$L_1(V)/L_0(V)$")
    ax.plot(Ms, r_lam2, color=ORANGE, lw=2.0, label=r"$\lambda_2(V)/\lambda_1(V)$")
    ax.axhline(free_rat, color=GREY, ls="-.", lw=1.1, label=r"free $L_1(0)/L_0(0)$")
    ax.set(xlim=(0, 1500), ylim=(0.98, 1.25), xlabel=r"interior barrier height $M$", ylabel=r"eigenvalue ratio")
    ax.legend(loc="upper right", fontsize=7.8)
    ax.set_title(r"(a) Ratio bound across mode crossing", fontsize=9.5)

    rs = [0.002, 0.008, 0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.7, 0.85]
    qs = []
    for rv in rs:
        k0 = free_k_mp(rv, 1.0, 0)
        k1 = free_k_mp(rv, 1.0, 1)
        qs.append((k1 / k0) ** 2)
    disk_rat = float((mp.besseljzero(1, 1) / mp.besseljzero(0, 1)) ** 2)
    bx.plot(rs, qs, "o-", color=BLUE, lw=1.6, ms=4.2, label=r"annulus $L_1(0)/L_0(0)$")
    bx.axhline(disk_rat, color=ORANGE, lw=1.5, ls="--", label=r"disk $(j_{1,1}/j_{0,1})^2$")
    bx.fill_between(rs, qs, disk_rat, color=ORANGE, alpha=0.12, lw=0)
    bx.set(xlim=(0, 0.9), ylim=(1.0, 2.68), xlabel=r"inner radius $r$", ylabel=r"free ratio $L_1(0)/L_0(0)$")
    bx.legend(loc="center right", fontsize=8)
    bx.set_title(r"(b) Annulus ceiling vs non-radial disk limit", fontsize=9.5)
    fig.tight_layout(w_pad=2.0)
    save(fig, FIG_DIR, "fig2_mode_crossing_and_disk")


def fig3_wronskian_and_green():
    r = 0.25
    Vfn = lambda x: np.where(x < 0.5, 40.0, 0.0)
    N_fig3 = 150
    L0_v, x_u, u0 = annulus_fd_eigvec(r, 1.0, 0, Vfn, N=N_fig3)
    L1_v, _, u1 = annulus_fd_eigvec(r, 1.0, 1, Vfn, N=N_fig3)
    b_match = bisect_float(lambda b: annulus_fd_eigs(r, b, 0, lambda x: np.zeros_like(x), N=N_fig3) - L0_v, 0.30, 1.0)
    _, x_z, z0 = annulus_fd_eigvec(r, b_match, 0, lambda x: np.zeros_like(x), N=N_fig3)
    _, _, z1 = annulus_fd_eigvec(r, b_match, 1, lambda x: np.zeros_like(x), N=N_fig3)

    u0_b = np.interp(x_z, x_u, u0)
    u1_b = np.interp(x_z, x_u, u1)
    # Approximate z_m'(b)/z_n'(b) by final interior grid point ratio z1[-1]/z0[-1]
    C = (np.interp(b_match, x_u, u1) / np.interp(b_match, x_u, u0)) * (z1[-1] / z0[-1])
    kernel = u1_b * z1 - C * u0_b * z0

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.0, 3.0))
    ax.plot(x_u, u1 / u0, color=ORANGE, lw=1.7, label=r"$u_1(x)/u_0(x)$ ($V \geq 0$)")
    ax.plot(x_z, z1 / z0, color=BLUE, lw=1.7, ls="--", label=r"$z_1(x)/z_0(x)$ (free on $(r,b)$)")
    ax.axvline(b_match, color=GREY, ls=":", lw=1.1)
    ax.annotate(rf"$b={b_match:.3f}$", xy=(b_match, 0.945), xytext=(b_match + 0.015, 0.942),
                fontsize=8, arrowprops={"arrowstyle": "-", "color": GREY, "lw": 0.8})
    ax.set(xlim=(r, 1.0), xlabel=r"radius $x$", ylabel=r"sector eigenfunction ratio")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=1, fontsize=8)
    ax.set_title(r"(a) Monotone sector ratios", fontsize=9.5)

    bx.plot(x_z, kernel, color=ORANGE, lw=1.7, label=r"$u_1 z_1 - C u_0 z_0$")
    bx.fill_between(x_z, kernel, 0.0, color=ORANGE, alpha=0.16, lw=0)
    bx.axhline(0.0, color=GREY, ls=":", lw=1.0)
    bx.set(xlim=(r, b_match), ylim=(float(np.min(kernel)) * 1.15, 0.03),
           xlabel=r"radius $x \in (r,b)$", ylabel=r"Green comparison kernel")
    bx.legend(loc="lower right", fontsize=8)
    bx.set_title(r"(b) Strictly negative pairing integrand", fontsize=9.5)
    fig.tight_layout(w_pad=2.0)
    save(fig, FIG_DIR, "fig3_wronskian_and_green_kernel")


def fig_intro():
    rs = [0.002, 0.01, 0.03, 0.08, 0.15, 0.25, 0.4, 0.6, 0.8]
    qs = [(free_k_mp(rv, 1.0, 1) / free_k_mp(rv, 1.0, 0)) ** 2 for rv in rs]
    disk_rat = float((mp.besseljzero(1, 1) / mp.besseljzero(0, 1)) ** 2)

    fig, ax = plt.subplots(figsize=(5.6, 3.0))
    ax.plot(rs, qs, "o-", color=BLUE, lw=1.8, ms=4.5, label=r"Radial universal ceiling $L_1(0)/L_0(0)$")
    ax.axhline(disk_rat, color=ORANGE, lw=1.5, ls="--", label=r"Disk limit $(j_{1,1}/j_{0,1})^2 \approx 2.539$")
    ax.fill_between(rs, 1.0, qs, color=BLUE, alpha=0.11, lw=0)

    # Plot a few sample radial potentials at r = 0.25
    r0 = 0.25
    for lbl, Vfn in [
        ("radial step", lambda x: np.where(x < 0.5, 40.0, 0.0)),
        ("double well", lambda x: np.where(np.abs(x - 0.625) < 0.08, 1500.0, 0.0)),
    ]:
        l0_1, l0_2 = annulus_fd_eigs(r0, 1.0, 0, Vfn, k_count=2)
        l1_1 = annulus_fd_eigs(r0, 1.0, 1, Vfn)
        ax.plot(r0, min(l0_2, l1_1) / l0_1, "s", color=GREEN, ms=5.5)
    ax.plot([], [], "s", color=GREEN, ms=5.5, label=r"Sample radial barriers ($r=0.25$)")
    ax.set(xlim=(0, 0.85), ylim=(1.0, 2.68), xlabel=r"inner hole radius $r$", ylabel=r"eigenvalue ratio $\lambda_2/\lambda_1$")
    ax.legend(loc="center right", fontsize=8)
    save(fig, INTRO_FIG_DIR, "fig1_annulus_modes_intro")


def main():
    fig1_envelope()
    fig2_crossing_and_disk()
    fig3_wronskian_and_green()
    fig_intro()
    print("Generated all figures in figures/ and intro/figures/")


if __name__ == "__main__":
    main()
