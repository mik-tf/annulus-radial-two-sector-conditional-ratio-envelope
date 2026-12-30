#!/usr/bin/env python3
"""Adversarial boundary-hypothesis scan for Theorem 1, Theorem 2, Theorem 3, and Lean hypotheses."""
import math
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
import mpmath as mp

mp.mp.dps = 40


def bisect_mp(fn, lo, hi, tol=mp.mpf("1e-34"), max_iter=180):
    flo, fhi = fn(lo), fn(hi)
    assert flo * fhi < 0
    a, b, fa = lo, hi, flo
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


def free_k_mp(r_str, b_str, j, root_index=1):
    r_m, b_m = mp.mpf(r_str), mp.mpf(b_str)

    def f(k):
        return mp.besselj(j, k * r_m) * mp.bessely(j, k * b_m) - mp.besselj(j, k * b_m) * mp.bessely(j, k * r_m)

    base = float(mp.pi / (b_m - r_m))
    lo_est = max(0.05, 0.3 * base)
    hi_est = (root_index + 1.5) * base + 2.0 * j + 4.0
    n_grid = 200
    step = (hi_est - lo_est) / n_grid
    count = 0
    k_lo, k_hi = None, None
    with mp.workdps(15):
        r_f, b_f = mp.mpf(r_str), mp.mpf(b_str)
        def ff(k):
            return mp.besselj(j, k * r_f) * mp.bessely(j, k * b_f) - mp.besselj(j, k * b_f) * mp.bessely(j, k * r_f)
        kp = mp.mpf(lo_est)
        vp = ff(kp)
        for idx in range(1, n_grid + 1):
            kc = mp.mpf(lo_est + idx * step)
            vc = ff(kc)
            if vp * vc < 0:
                count += 1
                if count == root_index:
                    k_lo, k_hi = mp.mpf(str(kp)), mp.mpf(str(kc))
                    break
            kp, vp = kc, vc
    if k_lo is None:
        raise RuntimeError("Root not found")
    return bisect_mp(f, k_lo, k_hi)


def annulus_fd_eigs(r, b, j, V_fn, N=220, k_count=1):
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


def main():
    print("=== ADVERSARIAL BOUNDARY-HYPOTHESIS SCAN ===")

    # B1: Inner-radius limit r -> 0+ approaching disk ratio (j_{1,1}/j_{0,1})^2
    j01, j11 = mp.besseljzero(0, 1), mp.besseljzero(1, 1)
    disk_ratio = (j11 / j01) ** 2
    print(f"[B1] Disk limit r -> 0+: target (j11/j01)^2 = {mp.nstr(disk_ratio, 12)}")
    for r_s in ["0.0001", "0.001", "0.01", "0.1", "0.5", "0.9"]:
        k0 = free_k_mp(r_s, "1.0", 0)
        k1 = free_k_mp(r_s, "1.0", 1)
        Q = (k1 / k0) ** 2
        assert Q < disk_ratio
        print(f"  r={r_s:6s}: L1(0)/L0(0)={mp.nstr(Q, 12)} < disk_ratio (gap={mp.nstr(disk_ratio - Q, 6)})")
    print("  STATUS: PASS")

    # B2: Thin-annulus limit r -> 1- (ratio -> 1+)
    print("[B2] Thin-annulus limit r -> 1-: ratio -> 1+:")
    for r_s in ["0.9", "0.95", "0.99"]:
        k0 = free_k_mp(r_s, "1.0", 0)
        k1 = free_k_mp(r_s, "1.0", 1)
        Q = (k1 / k0) ** 2
        assert Q > 1
        print(f"  r={r_s:5s}: L1(0)/L0(0)={mp.nstr(Q, 12)} > 1")
    print("  STATUS: PASS")

    # B3: Negative-potential hypothesis V >= 0 is necessary (inner negative well breaks ratio bound)
    r_num = 0.25
    L0_free = annulus_fd_eigs(r_num, 1.0, 0, lambda x: np.zeros_like(x))
    L1_free = annulus_fd_eigs(r_num, 1.0, 1, lambda x: np.zeros_like(x))
    free_ratio = L1_free / L0_free
    V_neg = lambda x: np.where(x < 0.45, -35.0, 0.0)
    L0_neg = annulus_fd_eigs(r_num, 1.0, 0, V_neg)
    L1_neg = annulus_fd_eigs(r_num, 1.0, 1, V_neg)
    assert L0_neg > 0 and (L1_neg / L0_neg > free_ratio)
    print(f"[B3] Negative-potential falsification (V=-35 on (0.25,0.45)): "
          f"L1(V)/L0(V)={L1_neg/L0_neg:.6f} > free={free_ratio:.6f} (confirms V >= 0 essential)")
    print("  STATUS: PASS")

    # B4: Thin-layer first-variation positivity vs negativity at V = 0
    # Inner thin spike vs outer thin spike: both must give L1(V)/L0(V) < L1(0)/L0(0)
    print("[B4] Thin-layer perturbation scan at V = 0 (inner and outer edges):")
    for label, Vfn in [
        ("inner_spike", lambda x: np.where(x < r_num + 0.02, 15.0, 0.0)),
        ("outer_spike", lambda x: np.where(x > 0.98, 15.0, 0.0)),
    ]:
        l0 = annulus_fd_eigs(r_num, 1.0, 0, Vfn)
        l1 = annulus_fd_eigs(r_num, 1.0, 1, Vfn)
        assert l1 / l0 < free_ratio
        print(f"  {label:12s}: L1/L0={l1/l0:.6f} < free={free_ratio:.6f}")
    print("  STATUS: PASS")

    # B5: Higher sector pairs (n, m) = (0, 3), (1, 3), (2, 3) with r = 0.4
    print("[B5] Higher angular sector pairs (n, m) at r = 0.4 with V = 25*(1 - x):")
    r4 = 0.4
    V_dec = lambda x: 25.0 * (1.0 - x)
    for (n, m) in [(0, 3), (1, 3), (2, 3)]:
        ln_v = annulus_fd_eigs(r4, 1.0, n, V_dec)
        lm_v = annulus_fd_eigs(r4, 1.0, m, V_dec)
        ln_0 = annulus_fd_eigs(r4, 1.0, n, lambda x: np.zeros_like(x))
        lm_0 = annulus_fd_eigs(r4, 1.0, m, lambda x: np.zeros_like(x))
        assert lm_v / ln_v < lm_0 / ln_0
        print(f"  ({n},{m}): Lm(V)/Ln(V)={lm_v/ln_v:.6f} < free={lm_0/ln_0:.6f}")
    print("  STATUS: PASS")

    # B6: Mode crossing boundary lambda_{0,2}(V) < L1(V) vs ratio bound
    V_cross = lambda x: np.where(np.abs(x - 0.625) < 0.08, 1500.0, 0.0)
    l0_1, l0_2 = annulus_fd_eigs(r_num, 1.0, 0, V_cross, k_count=2)
    l1_1 = annulus_fd_eigs(r_num, 1.0, 1, V_cross)
    assert l0_2 < l1_1 and (l0_2 / l0_1 < l1_1 / l0_1 < free_ratio)
    print(f"[B6] Mode crossing boundary: lam_{{0,2}}={l0_2:.4f} < L1={l1_1:.4f}, "
          f"lam2/lam1={l0_2/l0_1:.6f} < free={free_ratio:.6f}")
    print("  STATUS: PASS")

    print("ALL BOUNDARY SCANS PASSED")


if __name__ == "__main__":
    main()
