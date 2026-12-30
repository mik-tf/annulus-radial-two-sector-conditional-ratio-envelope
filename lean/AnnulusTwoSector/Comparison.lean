import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic

namespace AnnulusTwoSector

open Filter Topology MeasureTheory

/-- Step 1 (`sectorRatio_mono`): One-sign-change weighted Wronskian lemma. -/
theorem sectorRatio_mono
    (r b : ℝ) (hr : 0 < r) (hrb : r < b)
    (n m : ℕ) (hnm : n < m)
    (L_n L_m : ℝ)
    (u_n u_m u_n' u_m' : ℝ → ℝ)
    (hu_n_pos : ∀ x ∈ Set.Ioo r b, 0 < u_n x)
    (hu_m_pos : ∀ x ∈ Set.Ioo r b, 0 < u_m x)
    (hu_n_bc : u_n r = 0 ∧ u_n b = 0)
    (hu_m_bc : u_m r = 0 ∧ u_m b = 0)
    (hu_n_deriv : ∀ x ∈ Set.Icc r b, HasDerivAt u_n (u_n' x) x)
    (hu_m_deriv : ∀ x ∈ Set.Icc r b, HasDerivAt u_m (u_m' x) x)
    (h_end_n : 0 < u_n' r ∧ u_n' b < 0)
    (h_end_m : 0 < u_m' r ∧ u_m' b < 0)
    (hW_cont : ContinuousOn (fun t => t * (u_n t * u_m' t - u_m t * u_n' t)) (Set.Icc r b))
    (hW_deriv : ∀ x ∈ Set.Ioo r b,
      HasDerivAt (fun t => t * (u_n t * u_m' t - u_m t * u_n' t))
        (x * u_n x * u_m x * (((m : ℝ) ^ 2 - (n : ℝ) ^ 2) / x ^ 2 - (L_m - L_n))) x) :
    (∀ x ∈ Set.Ioo r b, 0 < x * (u_n x * u_m' x - u_m x * u_n' x)) ∧
    StrictMonoOn (fun x => u_m x / u_n x) (Set.Ioo r b) ∧
    (∀ x ∈ Set.Ioo r b, u_m' r / u_n' r < u_m x / u_n x ∧ u_m x / u_n x < u_m' b / u_n' b) ∧
    u_m' r / u_n' r < u_m' b / u_n' b := by
  let W : ℝ → ℝ := fun t => t * (u_n t * u_m' t - u_m t * u_n' t)
  let φ : ℝ → ℝ := fun x => ((m : ℝ) ^ 2 - (n : ℝ) ^ 2) / x ^ 2 - (L_m - L_n)
  have hWr : W r = 0 := by simp [W, hu_n_bc.1, hu_m_bc.1]
  have hWb : W b = 0 := by simp [W, hu_n_bc.2, hu_m_bc.2]
  have hmn_pos : (0 : ℝ) < (m : ℝ) ^ 2 - (n : ℝ) ^ 2 := by
    have hlt : (n : ℝ) < (m : ℝ) := by exact_mod_cast hnm
    nlinarith
  have hφ_anti : ∀ ⦃x y : ℝ⦄, 0 < x → x < y → φ y < φ x := by
    intro x y hx hxy
    have hx2 : 0 < x ^ 2 := pow_pos hx 2
    have hy2 : x ^ 2 < y ^ 2 := by nlinarith
    have hinv : ((m : ℝ) ^ 2 - (n : ℝ) ^ 2) / y ^ 2 < ((m : ℝ) ^ 2 - (n : ℝ) ^ 2) / x ^ 2 :=
      div_lt_div_of_pos_left hmn_pos hx2 hy2
    dsimp [φ]
    linarith
  have hW_pos : ∀ x ∈ Set.Ioo r b, 0 < W x := by
    intro x hx
    rcases le_total 0 (φ x) with hφx | hφx
    · have hsub : Set.Icc r x ⊆ Set.Icc r b := Set.Icc_subset_Icc_right hx.2.le
      have hderiv_pos : ∀ t ∈ interior (Set.Icc r x), 0 < deriv W t := by
        intro t ht
        rw [interior_Icc] at ht
        have htb : t ∈ Set.Ioo r b := ⟨ht.1, lt_trans ht.2 hx.2⟩
        have ht0 : 0 < t := lt_trans hr ht.1
        have hφt : 0 < φ t := lt_of_le_of_lt hφx (hφ_anti ht0 ht.2)
        rw [(hW_deriv t htb).deriv]
        have hun : 0 < u_n t := hu_n_pos t htb
        have hum : 0 < u_m t := hu_m_pos t htb
        exact mul_pos (mul_pos (mul_pos ht0 hun) hum) hφt
      have hmono : StrictMonoOn W (Set.Icc r x) :=
        strictMonoOn_of_deriv_pos (convex_Icc r x) (hW_cont.mono hsub) hderiv_pos
      have hrx := hmono ⟨le_rfl, hx.1.le⟩ ⟨hx.1.le, le_rfl⟩ hx.1
      linarith [hWr]
    · have hsub : Set.Icc x b ⊆ Set.Icc r b := Set.Icc_subset_Icc_left hx.1.le
      have hderiv_neg : ∀ t ∈ interior (Set.Icc x b), deriv W t < 0 := by
        intro t ht
        rw [interior_Icc] at ht
        have htb : t ∈ Set.Ioo r b := ⟨lt_trans hx.1 ht.1, ht.2⟩
        have hx0 : 0 < x := lt_trans hr hx.1
        have hφt : φ t < 0 := lt_of_lt_of_le (hφ_anti hx0 ht.1) hφx
        rw [(hW_deriv t htb).deriv]
        have ht0 : 0 < t := lt_trans hr htb.1
        have hun : 0 < u_n t := hu_n_pos t htb
        have hum : 0 < u_m t := hu_m_pos t htb
        exact mul_neg_of_pos_of_neg (mul_pos (mul_pos ht0 hun) hum) hφt
      have hanti : StrictAntiOn W (Set.Icc x b) :=
        strictAntiOn_of_deriv_neg (convex_Icc x b) (hW_cont.mono hsub) hderiv_neg
      have hxb := hanti ⟨le_rfl, hx.2.le⟩ ⟨hx.2.le, le_rfl⟩ hx.2
      linarith [hWb]
  have h_strictMono : StrictMonoOn (fun x => u_m x / u_n x) (Set.Ioo r b) := by
    have hcont : ContinuousOn (fun x => u_m x / u_n x) (Set.Ioo r b) := by
      intro x hx
      have hcc : x ∈ Set.Icc r b := ⟨hx.1.le, hx.2.le⟩
      have hd := (hu_m_deriv x hcc).div (hu_n_deriv x hcc) (ne_of_gt (hu_n_pos x hx))
      exact hd.continuousAt.continuousWithinAt
    have hderiv : ∀ x ∈ interior (Set.Ioo r b), 0 < deriv (fun t => u_m t / u_n t) x := by
      intro x hx
      rw [interior_Ioo] at hx
      have hcc : x ∈ Set.Icc r b := ⟨hx.1.le, hx.2.le⟩
      have hd := (hu_m_deriv x hcc).div (hu_n_deriv x hcc) (ne_of_gt (hu_n_pos x hx))
      change 0 < deriv (u_m / u_n) x
      rw [hd.deriv]
      have hx0 : 0 < x := lt_trans hr hx.1
      have hWx : 0 < W x := hW_pos x hx
      have hun2 : 0 < (u_n x) ^ 2 := sq_pos_of_pos (hu_n_pos x hx)
      have hnum : 0 < u_m' x * u_n x - u_m x * u_n' x := by
        have hW_eq : W x = x * (u_n x * u_m' x - u_m x * u_n' x) := rfl
        have hmul : 0 < u_n x * u_m' x - u_m x * u_n' x := by
          nlinarith
        linarith
      exact div_pos hnum hun2
    exact strictMonoOn_of_deriv_pos (convex_Ioo r b) hcont hderiv
  have h_end_ineq : ∀ x ∈ Set.Ioo r b, u_m' r / u_n' r < u_m x / u_n x ∧ u_m x / u_n x < u_m' b / u_n' b := by
    intro x hx
    constructor
    · let y : ℝ := (r + x) / 2
      have hry : r < y := by dsimp [y]; linarith [hx.1]
      have hyx : y < x := by dsimp [y]; linarith [hx.1]
      have hy_mem : y ∈ Set.Ioo r b := ⟨hry, lt_trans hyx hx.2⟩
      have h_yx_lt : u_m y / u_n y < u_m x / u_n x := h_strictMono hy_mem hx hyx
      have hr_cc : r ∈ Set.Icc r b := ⟨le_rfl, hrb.le⟩
      have h_tm : Tendsto (slope u_m r) (𝓝[>] r) (𝓝 (u_m' r)) :=
        (hasDerivAt_iff_tendsto_slope.mp (hu_m_deriv r hr_cc)).mono_left
          (nhdsWithin_mono _ (fun _ ht => ne_of_gt ht))
      have h_tn : Tendsto (slope u_n r) (𝓝[>] r) (𝓝 (u_n' r)) :=
        (hasDerivAt_iff_tendsto_slope.mp (hu_n_deriv r hr_cc)).mono_left
          (nhdsWithin_mono _ (fun _ ht => ne_of_gt ht))
      have h_tdiv : Tendsto (fun t => slope u_m r t / slope u_n r t) (𝓝[>] r) (𝓝 (u_m' r / u_n' r)) :=
        h_tm.div h_tn (ne_of_gt h_end_n.1)
      have h_ev : ∀ᶠ t in 𝓝[>] r, slope u_m r t / slope u_n r t ≤ u_m y / u_n y := by
        filter_upwards [Ioo_mem_nhdsGT hry] with t ht
        have htb : t ∈ Set.Ioo r b := ⟨ht.1, lt_trans ht.2 (lt_trans hyx hx.2)⟩
        have htr : t - r ≠ 0 := sub_ne_zero.mpr (ne_of_gt ht.1)
        have h_eq : slope u_m r t / slope u_n r t = u_m t / u_n t := by
          simp only [slope_def_field, hu_m_bc.1, hu_n_bc.1, sub_zero]
          field_simp [htr]
        rw [h_eq]
        exact (h_strictMono htb hy_mem ht.2).le
      have h_le : u_m' r / u_n' r ≤ u_m y / u_n y :=
        le_of_tendsto h_tdiv h_ev
      exact lt_of_le_of_lt h_le h_yx_lt
    · let z : ℝ := (x + b) / 2
      have hxz : x < z := by dsimp [z]; linarith [hx.2]
      have hzb : z < b := by dsimp [z]; linarith [hx.2]
      have hz_mem : z ∈ Set.Ioo r b := ⟨lt_trans hx.1 hxz, hzb⟩
      have h_xz_lt : u_m x / u_n x < u_m z / u_n z := h_strictMono hx hz_mem hxz
      have hb_cc : b ∈ Set.Icc r b := ⟨hrb.le, le_rfl⟩
      have h_tm : Tendsto (slope u_m b) (𝓝[<] b) (𝓝 (u_m' b)) :=
        (hasDerivAt_iff_tendsto_slope.mp (hu_m_deriv b hb_cc)).mono_left
          (nhdsWithin_mono _ (fun _ ht => ne_of_lt ht))
      have h_tn : Tendsto (slope u_n b) (𝓝[<] b) (𝓝 (u_n' b)) :=
        (hasDerivAt_iff_tendsto_slope.mp (hu_n_deriv b hb_cc)).mono_left
          (nhdsWithin_mono _ (fun _ ht => ne_of_lt ht))
      have h_tdiv : Tendsto (fun t => slope u_m b t / slope u_n b t) (𝓝[<] b) (𝓝 (u_m' b / u_n' b)) :=
        h_tm.div h_tn (ne_of_lt h_end_n.2)
      have h_ev : ∀ᶠ t in 𝓝[<] b, u_m z / u_n z ≤ slope u_m b t / slope u_n b t := by
        filter_upwards [Ioo_mem_nhdsLT hzb] with t ht
        have htb : t ∈ Set.Ioo r b := ⟨lt_trans hx.1 (lt_trans hxz ht.1), ht.2⟩
        have htb_ne : t - b ≠ 0 := sub_ne_zero.mpr (ne_of_lt ht.2)
        have h_eq : slope u_m b t / slope u_n b t = u_m t / u_n t := by
          simp only [slope_def_field, hu_m_bc.2, hu_n_bc.2, sub_zero]
          field_simp [htb_ne]
        rw [h_eq]
        exact (h_strictMono hz_mem htb ht.1).le
      have h_le : u_m z / u_n z ≤ u_m' b / u_n' b :=
        ge_of_tendsto h_tdiv h_ev
      exact lt_of_lt_of_le h_xz_lt h_le
  refine ⟨hW_pos, h_strictMono, h_end_ineq, ?_⟩
  let mid : ℝ := (r + b) / 2
  have hmid : mid ∈ Set.Ioo r b := ⟨by dsimp [mid]; linarith, by dsimp [mid]; linarith⟩
  exact lt_trans (h_end_ineq mid hmid).1 (h_end_ineq mid hmid).2

/-- Step 2 (`fixedGround_outerWall`): Green pairing with outer boundary cancellation. -/
theorem fixedGround_outerWall
    (r b : ℝ) (hr : 0 < r) (hrb : r < b)
    (u_n u_m z_n z_m V : ℝ → ℝ)
    (u_nb u_mb z_nb' z_mb' : ℝ)
    (L_nV L_mV L_n0 L_m0 : ℝ)
    (hu_pos : ∀ x ∈ Set.Ioo r b, 0 < u_n x ∧ 0 < u_m x)
    (hz_pos : ∀ x ∈ Set.Ioo r b, 0 < z_n x ∧ 0 < z_m x)
    (hV_nonneg : ∀ x ∈ Set.Ioo r b, 0 ≤ V x)
    (hb_signs : 0 < u_nb ∧ 0 < u_mb ∧ z_nb' < 0 ∧ z_mb' < 0)
    (h_ratio_u : ∀ x ∈ Set.Ioo r b, u_m x / u_n x < u_mb / u_nb)
    (h_ratio_z : ∀ x ∈ Set.Ioo r b, z_m x / z_n x < z_mb' / z_nb')
    (h_int_um_zm_pos : 0 < ∫ x in r..b, x * u_m x * z_m x)
    (h_int_n_able : IntervalIntegrable (fun x => x * V x * u_n x * z_n x) MeasureTheory.volume r b)
    (h_int_m_able : IntervalIntegrable (fun x => x * V x * u_m x * z_m x) MeasureTheory.volume r b)
    (hGreen_n : (L_nV - L_n0) * (∫ x in r..b, x * u_n x * z_n x) =
      (∫ x in r..b, x * V x * u_n x * z_n x) + b * u_nb * z_nb')
    (hGreen_m : (L_mV - L_m0) * (∫ x in r..b, x * u_m x * z_m x) =
      (∫ x in r..b, x * V x * u_m x * z_m x) + b * u_mb * z_mb')
    (hMatch : L_nV = L_n0) :
    (∀ x ∈ Set.Ioo r b,
      u_m x * z_m x < ((u_mb / u_nb) * (z_mb' / z_nb')) * (u_n x * z_n x)) ∧
    L_mV ≤ L_m0 := by
  let C : ℝ := (u_mb / u_nb) * (z_mb' / z_nb')
  have hC_pos : 0 < C := by
    have h1 : 0 < u_mb / u_nb := div_pos hb_signs.2.1 hb_signs.1
    have h2 : 0 < z_mb' / z_nb' := div_pos_of_neg_of_neg hb_signs.2.2.2 hb_signs.2.2.1
    exact mul_pos h1 h2
  have h_ptwise : ∀ x ∈ Set.Ioo r b, u_m x * z_m x < C * (u_n x * z_n x) := by
    intro x hx
    have hun : 0 < u_n x := (hu_pos x hx).1
    have hum : 0 < u_m x := (hu_pos x hx).2
    have hzn : 0 < z_n x := (hz_pos x hx).1
    have hzm : 0 < z_m x := (hz_pos x hx).2
    have hru : u_m x / u_n x < u_mb / u_nb := h_ratio_u x hx
    have hrz : z_m x / z_n x < z_mb' / z_nb' := h_ratio_z x hx
    have hru_pos : 0 < u_m x / u_n x := div_pos hum hun
    have hrz_pos : 0 < z_m x / z_n x := div_pos hzm hzn
    have hprod_div : (u_m x / u_n x) * (z_m x / z_n x) < C :=
      mul_lt_mul'' hru hrz hru_pos.le hrz_pos.le
    have hden_pos : 0 < u_n x * z_n x := mul_pos hun hzn
    have h_eq : (u_m x / u_n x) * (z_m x / z_n x) = (u_m x * z_m x) / (u_n x * z_n x) := by
      field_simp
    rw [h_eq, div_lt_iff₀ hden_pos] at hprod_div
    exact hprod_div
  have h_int_ineq :
      (∫ x in r..b, x * V x * u_m x * z_m x) ≤ C * (∫ x in r..b, x * V x * u_n x * z_n x) := by
    have h_smul : C * (∫ x in r..b, x * V x * u_n x * z_n x) =
        ∫ x in r..b, C * (x * V x * u_n x * z_n x) := by
      rw [← intervalIntegral.integral_const_mul]
    rw [h_smul]
    apply intervalIntegral.integral_mono_ae_restrict hrb.le h_int_m_able (h_int_n_able.const_mul C)
    have h_ae : ∀ᵐ x ∂(volume.restrict (Set.Icc r b)), x ∈ Set.Ioo r b := by
      rw [ae_restrict_iff' measurableSet_Icc]
      have h_ne_r : ∀ᵐ x ∂volume, x ≠ r := ae_iff.mpr (by simp)
      have h_ne_b : ∀ᵐ x ∂volume, x ≠ b := ae_iff.mpr (by simp)
      filter_upwards [h_ne_r, h_ne_b] with x hxr hxb hx_icc
      exact ⟨lt_of_le_of_ne hx_icc.1 (Ne.symm hxr), lt_of_le_of_ne hx_icc.2 hxb⟩
    filter_upwards [h_ae] with x hx
    have hx0 : 0 ≤ x := (lt_trans hr hx.1).le
    have hxV : 0 ≤ x * V x := mul_nonneg hx0 (hV_nonneg x hx)
    have hle := (mul_le_mul_of_nonneg_left (h_ptwise x hx).le hxV)
    calc x * V x * u_m x * z_m x
        = (x * V x) * (u_m x * z_m x) := by ring
      _ ≤ (x * V x) * (C * (u_n x * z_n x)) := hle
      _ = C * (x * V x * u_n x * z_n x) := by ring
  have hGreen_n0 : (∫ x in r..b, x * V x * u_n x * z_n x) + b * u_nb * z_nb' = 0 := by
    rw [← hGreen_n, hMatch, sub_self, zero_mul]
  have h_bdry_cancel : C * (b * u_nb * z_nb') = b * u_mb * z_mb' := by
    have hun_ne : u_nb ≠ 0 := ne_of_gt hb_signs.1
    have hzn_ne : z_nb' ≠ 0 := ne_of_lt hb_signs.2.2.1
    dsimp [C]
    field_simp [hun_ne, hzn_ne]
  have h_rhs_nonpos : (∫ x in r..b, x * V x * u_m x * z_m x) + b * u_mb * z_mb' ≤ 0 := by
    have h_jn : b * u_nb * z_nb' = -(∫ x in r..b, x * V x * u_n x * z_n x) := by linarith
    have h_eq : b * u_mb * z_mb' = -C * (∫ x in r..b, x * V x * u_n x * z_n x) := by
      calc b * u_mb * z_mb'
          = C * (b * u_nb * z_nb') := h_bdry_cancel.symm
        _ = C * (-(∫ x in r..b, x * V x * u_n x * z_n x)) := by rw [h_jn]
        _ = -C * (∫ x in r..b, x * V x * u_n x * z_n x) := by ring
    linarith [h_int_ineq, h_eq]
  have h_lhs_nonpos : (L_mV - L_m0) * (∫ x in r..b, x * u_m x * z_m x) ≤ 0 := by
    rw [hGreen_m]
    exact h_rhs_nonpos
  have h_diff_nonpos : L_mV - L_m0 ≤ 0 := by
    by_contra h_pos
    push Not at h_pos
    have h_prod_pos : 0 < (L_mV - L_m0) * (∫ x in r..b, x * u_m x * z_m x) :=
      mul_pos h_pos h_int_um_zm_pos
    linarith
  exact ⟨h_ptwise, sub_nonpos.mp h_diff_nonpos⟩

/-- Step 3 (`freeRatio_strictMono`): Rellich identity and free ratio strict monotonicity. -/
theorem freeRatio_strictMono
    (r : ℝ) (hr : 0 < r) (hr1 : r < 1)
    (L_n L_m A_n A_m B_n B_m dL_n dL_m : ℝ → ℝ)
    (hL_pos : ∀ b ∈ Set.Ioc r 1, 0 < L_n b ∧ 0 < L_m b)
    (hA_pos : ∀ b ∈ Set.Ioc r 1, 0 < A_n b ∧ 0 < A_m b)
    (hB_pos : ∀ b ∈ Set.Ioc r 1, 0 < B_n b ∧ 0 < B_m b)
    (hRellich_n : ∀ b ∈ Set.Ioc r 1, B_n b - A_n b = 2 * L_n b)
    (hRellich_m : ∀ b ∈ Set.Ioc r 1, B_m b - A_m b = 2 * L_m b)
    (hEndRatio : ∀ b ∈ Set.Ioc r 1, A_m b / A_n b < B_m b / B_n b)
    (hHadamard_n : ∀ b ∈ Set.Ioc r 1, HasDerivAt L_n (dL_n b) b ∧ dL_n b = -B_n b / b)
    (hHadamard_m : ∀ b ∈ Set.Ioc r 1, HasDerivAt L_m (dL_m b) b ∧ dL_m b = -B_m b / b) :
    (∀ b ∈ Set.Ioc r 1, B_m b / L_m b < B_n b / L_n b) ∧
    (∀ b ∈ Set.Ioc r 1, 0 < (dL_m b * L_n b - L_m b * dL_n b) / (L_n b) ^ 2) ∧
    StrictMonoOn (fun b => L_m b / L_n b) (Set.Ioc r 1) := by
  have hB_over_L : ∀ b ∈ Set.Ioc r 1, B_m b / L_m b < B_n b / L_n b := by
    intro b hb
    have hAn : 0 < A_n b := (hA_pos b hb).1
    have hBn : 0 < B_n b := (hB_pos b hb).1
    have hLn : 0 < L_n b := (hL_pos b hb).1
    have hLm : 0 < L_m b := (hL_pos b hb).2
    have hcross1 : A_m b * B_n b < B_m b * A_n b := by
      have h := hEndRatio b hb
      rw [div_lt_div_iff₀ hAn hBn] at h
      exact h
    have hRn := hRellich_n b hb
    have hRm := hRellich_m b hb
    have hAn_eq : A_n b = B_n b - 2 * L_n b := by linarith
    have hAm_eq : A_m b = B_m b - 2 * L_m b := by linarith
    rw [hAn_eq, hAm_eq] at hcross1
    have hcross2 : B_m b * L_n b < B_n b * L_m b := by
      linarith
    rw [div_lt_div_iff₀ hLm hLn]
    exact hcross2
  have h_deriv_pos : ∀ b ∈ Set.Ioc r 1, 0 < (dL_m b * L_n b - L_m b * dL_n b) / (L_n b) ^ 2 := by
    intro b hb
    have hb0 : 0 < b := lt_trans hr hb.1
    have hLn : 0 < L_n b := (hL_pos b hb).1
    have hLm : 0 < L_m b := (hL_pos b hb).2
    have hB_lt : B_m b * L_n b < B_n b * L_m b := by
      have h := hB_over_L b hb
      rw [div_lt_div_iff₀ hLm hLn] at h
      exact h
    have hdn : dL_n b = -B_n b / b := (hHadamard_n b hb).2
    have hdm : dL_m b = -B_m b / b := (hHadamard_m b hb).2
    have hnum_eq : dL_m b * L_n b - L_m b * dL_n b = (B_n b * L_m b - B_m b * L_n b) / b := by
      rw [hdn, hdm]
      field_simp [ne_of_gt hb0]
      ring
    rw [hnum_eq]
    exact div_pos (div_pos (sub_pos.mpr hB_lt) hb0) (sq_pos_of_pos hLn)
  refine ⟨hB_over_L, h_deriv_pos, ?_⟩
  have hcont : ContinuousOn (fun b => L_m b / L_n b) (Set.Ioc r 1) := by
    intro b hb
    have hd := ((hHadamard_m b hb).1).div ((hHadamard_n b hb).1) (ne_of_gt (hL_pos b hb).1)
    exact hd.continuousAt.continuousWithinAt
  have hderiv_int : ∀ b ∈ interior (Set.Ioc r 1), 0 < deriv (fun t => L_m t / L_n t) b := by
    intro b hb
    rw [interior_Ioc] at hb
    have hbioc : b ∈ Set.Ioc r 1 := ⟨hb.1, hb.2.le⟩
    have hd := ((hHadamard_m b hbioc).1).div ((hHadamard_n b hbioc).1) (ne_of_gt (hL_pos b hbioc).1)
    change 0 < deriv (L_m / L_n) b
    rw [hd.deriv]
    exact h_deriv_pos b hbioc
  exact strictMonoOn_of_deriv_pos (convex_Ioc r 1) hcont hderiv_int

/-- Step 4 (`annulus_ratio_chain`): Universal Dirichlet annulus ratio bound across
possible radial mode crossings (`λ_2(V) ≤ L_1(V)`). -/
theorem annulus_ratio_chain
    (L_nV L_mV L_n0b L_m0b L_n01 L_m01 lam1V lam2V : ℝ)
    (hpos : 0 < L_nV ∧ 0 < L_n0b ∧ 0 < L_n01)
    (hMatch : L_nV = L_n0b)
    (hEnv : L_mV ≤ L_m0b)
    (hFree : L_m0b / L_n0b ≤ L_m01 / L_n01)
    (hGround : lam1V = L_nV)
    (hSecond : lam2V ≤ L_mV) :
    lam2V / lam1V ≤ L_mV / L_nV ∧
    L_mV / L_nV ≤ L_m0b / L_n0b ∧
    L_m0b / L_n0b ≤ L_m01 / L_n01 ∧
    lam2V / lam1V ≤ L_m01 / L_n01 ∧
    (L_m0b / L_n0b < L_m01 / L_n01 → lam2V / lam1V < L_m01 / L_n01) := by
  have h1 : lam2V / lam1V ≤ L_mV / L_nV := by
    rw [hGround]
    exact div_le_div_of_nonneg_right hSecond hpos.1.le
  have h2 : L_mV / L_nV ≤ L_m0b / L_n0b := by
    rw [hMatch]
    exact div_le_div_of_nonneg_right hEnv hpos.2.1.le
  have h4 : lam2V / lam1V ≤ L_m01 / L_n01 :=
    le_trans h1 (le_trans h2 hFree)
  refine ⟨h1, h2, hFree, h4, ?_⟩
  intro hlt
  exact lt_of_le_of_lt (le_trans h1 h2) hlt

end AnnulusTwoSector
