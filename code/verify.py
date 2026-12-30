#!/usr/bin/env python3
"""Pure-Python numerical verification (mpmath + NumPy, zero scipy) for:
Two-Sector Conditional Fixed-Ground Envelope and Universal Ratio Bound on the 2D Dirichlet Annulus.
"""
import math
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import time
import numpy as np
import mpmath as mp

mp.mp.dps = 50


def bisect_mp(fn, lo, hi, tol=mp.mpf("1e-44"), max_iter=200):
    """Pure-mpmath bisection rootfinder on [lo, hi] with opposite endpoint signs."""
    flo = fn(lo)
    fhi = fn(hi)
    if flo == 0:
        return lo
    if fhi == 0:
        return hi
    assert flo * fhi < 0, f"Bracket endpoints must have opposite signs: {flo}, {fhi}"
    a, b = lo, hi
    fa = flo
    for _ in range(max_iter):
        mid = (a + b) / 2
        if abs(b - a) < tol:
            return mid
        fmid = fn(mid)
        if fmid == 0:
            return mid
        if fa * fmid < 0:
            b = mid
        else:
            a, fa = mid, fmid
    return (a + b) / 2


def bisect_float(fn, lo, hi, tol=1e-12, max_iter=100):
    """Pure-Python bisection rootfinder on floats."""
    flo = fn(lo)
    fhi = fn(hi)
    if flo == 0.0:
        return lo
    if fhi == 0.0:
        return hi
    assert flo * fhi < 0.0, f"Bracket endpoints must have opposite signs: {flo}, {fhi}"
    a, b = float(lo), float(hi)
    fa = flo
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


def free_k_mp(r_str, b_str, j, root_index=1):
    """Return the root_index-th positive root k of J_j(kr)Y_j(kb) - J_j(kb)Y_j(kr) = 0 at 50-digit precision."""
    r_m, b_m = mp.mpf(r_str), mp.mpf(b_str)

    def f(k):
        return mp.besselj(j, k * r_m) * mp.bessely(j, k * b_m) - mp.besselj(j, k * b_m) * mp.bessely(j, k * r_m)

    # Scan upward at fast working precision (dps=15) to bracket the root_index-th root cleanly
    base = float(mp.pi / (b_m - r_m))
    hi_est = (root_index + 1.5) * base + 2.0 * j + 4.0
    n_grid = 200
    lo_est = max(0.05, 0.3 * base)
    step = (hi_est - lo_est) / n_grid
    roots_found = 0
    k_lo, k_hi = None, None
    with mp.workdps(15):
        r_f, b_f = mp.mpf(r_str), mp.mpf(b_str)
        def f_fast(k):
            return mp.besselj(j, k * r_f) * mp.bessely(j, k * b_f) - mp.besselj(j, k * b_f) * mp.bessely(j, k * r_f)
        k_prev = mp.mpf(lo_est)
        v_prev = f_fast(k_prev)
        for idx in range(1, n_grid + 1):
            k_cur = mp.mpf(lo_est + idx * step)
            v_cur = f_fast(k_cur)
            if v_prev * v_cur < 0:
                roots_found += 1
                if roots_found == root_index:
                    k_lo, k_hi = mp.mpf(str(k_prev)), mp.mpf(str(k_cur))
                    break
            k_prev, v_prev = k_cur, v_cur
    if k_lo is None:
        raise RuntimeError(f"Root {root_index} not found for r={r_str}, b={b_str}, j={j}")
    return bisect_mp(f, k_lo, k_hi)


def annulus_fd_eigs(r, b, j, V_fn, N=200, k_count=1):
    """Pure-NumPy symmetric finite-difference radial Sturm-Liouville eigensolver on (r, b)."""
    h = (b - r) / (N + 1)
    rho = np.linspace(r + h, b - h, N)
    V_grid = V_fn(rho)
    # Build tridiagonal symmetric matrix for u_i = sqrt(rho_i) * R(rho_i)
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


def annulus_fd_eigvec(r, b, j, V_fn, N=200):
    """Return (L_j, x_grid, R_grid) with R > 0 normalized in x dx on (r, b)."""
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
    norm = math.sqrt(float(np.sum(rho * R * R) * h))
    R /= norm
    return float(evals[0]), rho, R


def main():
    t0 = time.time()
    print("=== VERIFY: 2D DIRICHLET ANNULUS TWO-SECTOR ENVELOPE & RATIO BOUND ===")

    # 1. 50-digit benchmark at r = 1/2, b in {3/4, 1}, j in {0, 1}
    print("\n1. 50-digit C99 rational benchmark (r = 1/2, b = 3/4 and b = 1):")
    c99_bounds = {
        ("0.75", 0): (mp.mpf(10306278) / 65536, mp.mpf(10306549) / 65536),
        ("0.75", 1): (mp.mpf(10476459) / 65536, mp.mpf(10477272) / 65536),
        ("1.0", 0): (mp.mpf(2556691) / 65536, mp.mpf(2556858) / 65536),
        ("1.0", 1): (mp.mpf(2678369) / 65536, mp.mpf(2678867) / 65536),
    }
    ratios_bench = {}
    for b_str in ["0.75", "1.0"]:
        k0 = free_k_mp("0.5", b_str, 0)
        k1 = free_k_mp("0.5", b_str, 1)
        L0, L1 = k0 ** 2, k1 ** 2
        assert c99_bounds[(b_str, 0)][0] < L0 < c99_bounds[(b_str, 0)][1]
        assert c99_bounds[(b_str, 1)][0] < L1 < c99_bounds[(b_str, 1)][1]
        ratios_bench[b_str] = L1 / L0
        print(f"  b={b_str}: L0={mp.nstr(L0, 22)}, L1={mp.nstr(L1, 22)}, L1/L0={mp.nstr(L1 / L0, 22)}")
    assert ratios_bench["0.75"] < ratios_bench["1.0"]
    print("  Verified all 4 Bessel eigenvalues lie strictly inside the C99 certified dyadic brackets.")

    # 2. Rellich identity B_j - A_j = 2 L_j, B_m/B_n > A_m/A_n, and d/db (L_m/L_n) > 0 (r = 0.3)
    print("\n2. Rellich identity and free ratio strict monotonicity (r = 0.3, dps=50):")
    r_val = mp.mpf("0.3")
    prev_R10 = mp.mpf(0)
    prev_R20 = mp.mpf(0)
    prev_R21 = mp.mpf(0)
    max_rellich_err = mp.mpf(0)
    for b_str in ["0.5", "0.7", "0.9", "1.0"]:
        b_val = mp.mpf(b_str)
        data = {}
        for j in (0, 1, 2):
            k = free_k_mp("0.3", b_str, j)
            L = k ** 2

            def z_fn(x, jj=j, kk=k):
                return mp.besselj(jj, kk * x) * mp.bessely(jj, kk * r_val) - mp.bessely(jj, kk * x) * mp.besselj(jj, kk * r_val)

            def zp_fn(x, jj=j, kk=k):
                return kk * (mp.besselj(jj, kk * x, derivative=1) * mp.bessely(jj, kk * r_val)
                             - mp.bessely(jj, kk * x, derivative=1) * mp.besselj(jj, kk * r_val))

            norm2 = mp.quad(lambda x: x * (z_fn(x) ** 2), [r_val, b_val], maxdegree=6)
            A_j = (r_val ** 2) * (zp_fn(r_val) ** 2) / norm2
            B_j = (b_val ** 2) * (zp_fn(b_val) ** 2) / norm2
            err = abs(B_j - A_j - 2 * L)
            if err > max_rellich_err:
                max_rellich_err = err
            assert err < mp.mpf("1e-35"), f"Rellich error too large: {err}"
            data[j] = (L, A_j, B_j)
        for (n, m) in [(0, 1), (0, 2), (1, 2)]:
            Ln, An, Bn = data[n]
            Lm, Am, Bm = data[m]
            assert Bm / Bn > Am / An
            assert Bm / Lm < Bn / Ln
        R10 = data[1][0] / data[0][0]
        R20 = data[2][0] / data[0][0]
        R21 = data[2][0] / data[1][0]
        assert R10 > prev_R10 and R20 > prev_R20 and R21 > prev_R21
        prev_R10, prev_R20, prev_R21 = R10, R20, R21
        print(f"  b={b_str}: L1/L0={mp.nstr(R10, 12)}, L2/L0={mp.nstr(R20, 12)}, L2/L1={mp.nstr(R21, 12)} | "
              f"B1/B0={mp.nstr(data[1][2]/data[0][2], 7)} > A1/A0={mp.nstr(data[1][1]/data[0][1], 7)}")
    print(f"  max |B_j - A_j - 2 L_j| = {mp.nstr(max_rellich_err, 4)}")

    # 3. Conditional envelope & Green pointwise inequality across (n, m) and adversarial V >= 0
    print("\n3. Conditional fixed-ground envelope across (n, m) and adversarial V >= 0 (r = 0.25):")
    r_num = 0.25
    N_fd = 150
    pots = [
        ("inner_step", lambda x: np.where(x < 0.5, 40.0, 0.0)),
        ("mid_bump", lambda x: 80.0 * np.exp(-((x - 0.6) / 0.08) ** 2)),
        ("linear_up", lambda x: 50.0 * (x - r_num)),
        ("oscillatory", lambda x: 30.0 * (1.0 + np.sin(14.0 * np.pi * (x - r_num)))),
        ("double_well", lambda x: np.where(np.abs(x - 0.625) < 0.08, 1500.0, 0.0)),
    ]
    for name, Vfn in pots:
        for (n, m) in [(0, 1), (0, 2), (1, 2)]:
            Ln_V = annulus_fd_eigs(r_num, 1.0, n, Vfn, N_fd)
            Lm_V = annulus_fd_eigs(r_num, 1.0, m, Vfn, N_fd)
            b_match = bisect_float(
                lambda b: annulus_fd_eigs(r_num, b, n, lambda x: np.zeros_like(x), N_fd) - Ln_V,
                r_num + 0.02, 1.0, tol=1e-8
            )
            Lm_b = annulus_fd_eigs(r_num, b_match, m, lambda x: np.zeros_like(x), N_fd)
            Lm_1 = annulus_fd_eigs(r_num, 1.0, m, lambda x: np.zeros_like(x), N_fd)
            Ln_1 = annulus_fd_eigs(r_num, 1.0, n, lambda x: np.zeros_like(x), N_fd)
            assert Lm_V < Lm_b
            assert Lm_V / Ln_V < Lm_b / Ln_V < Lm_1 / Ln_1
            print(f"  {name:11s} ({n},{m}): b={b_match:.5f} | Lm(V)={Lm_V:7.3f} < Lm(0;b)={Lm_b:7.3f} | "
                  f"ratio={Lm_V/Ln_V:.5f} < env={Lm_b/Ln_V:.5f} < free={Lm_1/Ln_1:.5f}")

    # Verify Wronskian & Green kernel pointwise signs for inner_step
    L0_v, x_u, u0 = annulus_fd_eigvec(r_num, 1.0, 0, pots[0][1], N_fd)
    L1_v, _, u1 = annulus_fd_eigvec(r_num, 1.0, 1, pots[0][1], N_fd)
    ratio_u = u1 / u0
    assert np.all(np.diff(ratio_u) > 0), "u1/u0 must be strictly increasing"
    b_step = bisect_float(
        lambda b: annulus_fd_eigs(r_num, b, 0, lambda x: np.zeros_like(x), N_fd) - L0_v,
        r_num + 0.02, 1.0, tol=1e-11
    )
    _, x_z, z0 = annulus_fd_eigvec(r_num, b_step, 0, lambda x: np.zeros_like(x), N_fd)
    _, _, z1 = annulus_fd_eigvec(r_num, b_step, 1, lambda x: np.zeros_like(x), N_fd)
    ratio_z = z1 / z0
    assert np.all(np.diff(ratio_z) > 0), "z1/z0 must be strictly increasing"
    u0_b = np.interp(x_z, x_u, u0)
    u1_b = np.interp(x_z, x_u, u1)
    C_step = (np.interp(b_step, x_u, u1) / np.interp(b_step, x_u, u0)) * (z1[-1] / z0[-1])
    kernel_step = u1_b * z1 - C_step * u0_b * z0
    assert np.all(kernel_step < 0), "Green comparison kernel must be strictly negative on (r, b)"
    print("  Verified u1/u0, z1/z0 strictly increasing and Green kernel u1*z1 - C*u0*z0 < 0 (0 violations).")

    # 4. Outer-wall sharpness at b = 0.65 (r = 0.25)
    b_tgt = 0.65
    N_wall = 280
    L0_tgt = annulus_fd_eigs(r_num, b_tgt, 0, lambda x: np.zeros_like(x), N_wall)
    L1_tgt = annulus_fd_eigs(r_num, b_tgt, 1, lambda x: np.zeros_like(x), N_wall)
    print(f"\n4. Outer-wall sharpness at r=0.25, b={b_tgt} (L1(0;b)={L1_tgt:.6f}):")
    prev_gap = 1e9
    for eps in [0.08, 0.04, 0.02, 0.01]:
        M_wall = bisect_float(
            lambda M: annulus_fd_eigs(r_num, 1.0, 0, lambda x: np.where(x >= b_tgt - eps, M, 0.0), N_wall) - L0_tgt,
            0.0, 2e6, tol=1e-3
        )
        L1_wall = annulus_fd_eigs(r_num, 1.0, 1, lambda x: np.where(x >= b_tgt - eps, M_wall, 0.0), N_wall)
        gap = L1_tgt - L1_wall
        assert 0.0 < gap < prev_gap
        prev_gap = gap
        print(f"  eps={eps:.3f}, M={M_wall:10.2f}: L1(wall)={L1_wall:.6f}, gap={gap:.6f}")

    # 5. Theorem 2: Free ordering L1(0) < lam_{0,2}(0) and radial mode crossing lambda_{0,2}(V) < L1(V)
    print("\n5. Theorem 2: Free mode order L1(0) < lam_{0,2}(0) & interior-barrier mode crossing:")
    for r_s in ["0.01", "0.1", "0.25", "0.5", "0.8"]:
        k0_1 = free_k_mp(r_s, "1.0", 0, root_index=1)
        k1_1 = free_k_mp(r_s, "1.0", 1, root_index=1)
        k0_2 = free_k_mp(r_s, "1.0", 0, root_index=2)
        L0_1, L1_1, L0_2 = k0_1 ** 2, k1_1 ** 2, k0_2 ** 2
        assert L0_1 < L1_1 < L0_2
        print(f"  r={r_s:4s}: L0={mp.nstr(L0_1, 10)} < L1={mp.nstr(L1_1, 10)} < lam_{{0,2}}={mp.nstr(L0_2, 10)}")

    dw_fn = pots[4][1]
    lam0_1, lam0_2 = annulus_fd_eigs(r_num, 1.0, 0, dw_fn, N_fd, k_count=2)
    L1_dw = annulus_fd_eigs(r_num, 1.0, 1, dw_fn, N_fd, k_count=1)
    lam2_dw = min(float(lam0_2), float(L1_dw))
    L0_free = annulus_fd_eigs(r_num, 1.0, 0, lambda x: np.zeros_like(x), N_fd)
    L1_free = annulus_fd_eigs(r_num, 1.0, 1, lambda x: np.zeros_like(x), N_fd)
    assert lam0_2 < L1_dw, "Double-well barrier should trigger mode crossing lam_{0,2}(V) < L1(V)"
    assert lam2_dw / lam0_1 < L1_dw / lam0_1 < L1_free / L0_free
    print(f"  Double-well crossing (r=0.25): lam_{{0,2}}={lam0_2:.4f} < L1={L1_dw:.4f} | "
          f"lam2/lam1={lam2_dw/lam0_1:.5f} < L1/L0={L1_dw/lam0_1:.5f} < free={L1_free/L0_free:.5f}")

    # 6. Theorem 3: Non-radial disk limit breaking (j11/j01)^2 > L1(0)/L0(0) for all r in (0, 1)
    j01 = mp.besseljzero(0, 1)
    j11 = mp.besseljzero(1, 1)
    disk_ratio = (j11 / j01) ** 2
    print(f"\n6. Theorem 3: Disk ratio (j11/j01)^2 = {mp.nstr(disk_ratio, 15)} > L1(0)/L0(0):")
    prev_Q = disk_ratio
    for r_s in ["0.001", "0.01", "0.05", "0.25", "0.5", "0.8"]:
        k0 = free_k_mp(r_s, "1.0", 0)
        k1 = free_k_mp(r_s, "1.0", 1)
        Q = (k1 / k0) ** 2
        assert Q < prev_Q, f"Q(r) must decrease strictly in r: {Q} vs {prev_Q}"
        prev_Q = Q
        print(f"  r={r_s:5s}: Q(r) = {mp.nstr(Q, 12)} < disk_ratio")

    # 2D Cartesian FD non-radial counterexample on annulus r = 0.25 with interior disk D = B_{0.22}(0.625, 0)
    N2d = 32
    xs = np.linspace(-1.0, 1.0, N2d + 2)[1:-1]
    h2 = 2.0 / (N2d + 1)
    X, Y = np.meshgrid(xs, xs, indexing="ij")
    R2 = np.hypot(X, Y)
    in_ann = (R2 > r_num) & (R2 < 1.0)
    idx_map = np.full((N2d, N2d), -1, dtype=int)
    pts = np.argwhere(in_ann)
    n_dof = len(pts)
    for k_idx, (ix, iy) in enumerate(pts):
        idx_map[ix, iy] = k_idx
    H2d = np.zeros((n_dof, n_dof), dtype=float)
    in_disk = np.hypot(X - 0.625, Y) < 0.22
    M_nr = 2500.0
    for k_idx, (ix, iy) in enumerate(pts):
        H2d[k_idx, k_idx] = 4.0 / (h2 * h2) + (0.0 if in_disk[ix, iy] else M_nr)
        for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            nx, ny = ix + dx, iy + dy
            if 0 <= nx < N2d and 0 <= ny < N2d:
                nb = idx_map[nx, ny]
                if nb >= 0:
                    H2d[k_idx, nb] = -1.0 / (h2 * h2)
    ev2d = np.linalg.eigvalsh(H2d)
    nr_ratio = float(ev2d[1] / ev2d[0])
    assert nr_ratio > L1_free / L0_free
    print(f"  2D non-radial witness (r=0.25, M={M_nr:.0f}): lam2/lam1={nr_ratio:.5f} > L1(0)/L0(0)={L1_free/L0_free:.5f}")

    print("\nALL VERIFY CHECKS PASSED")


if __name__ == "__main__":
    main()
