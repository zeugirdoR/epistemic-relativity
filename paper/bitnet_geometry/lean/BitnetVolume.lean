import Mathlib

/-!
# A lower bound for the volume of a bitnet

A bitnet is a directed acyclic graph of `n` binary nodes. Node `k` owns one coin for each state of
its parents. The Fisher metric is diagonal, with entries `reach c / (θ c * (1 - θ c))`, where
`reach c` is the probability that coin `c` is the one used (Rodríguez 2004, eq. (10)). The volume is
the integral of the square root of the determinant over the open cube (eq. (13)).

`Net.lower_le_volume` proves `L ≤ V` for every bitnet, with `L = ∏ B(aᵢ)^(2^|pa i|)` and
`aᵢ = -1 + ∑_{k child of i} 2^(|pa k| - |pa i| - 1)` (eq. (33), (34)).
-/

open MeasureTheory Finset

noncomputable section
namespace Bitnet

/-- A net on nodes `0, …, n-1`; arrows go from smaller to larger numbers (any DAG can be so numbered). -/
structure Net (n : ℕ) where
  pa : Fin n → Finset (Fin n)
  lt : ∀ {i k}, i ∈ pa k → i < k

abbrev State (n : ℕ) := Fin n → Bool

/-- Probability that a coin with bias `t` shows `b`. -/
def bit (t : ℝ) (b : Bool) : ℝ := if b then t else 1 - t

/-- `B r = ∫₀¹ (t(1-t))^(r/2) dt`. -/
def B (r : ℝ) : ℝ := ∫ t in Set.Ioo (0:ℝ) 1, (t * (1 - t)) ^ (r / 2)

variable {n : ℕ} (G : Net n)

/-- One coin per node and state of its parents. -/
abbrev Net.Coin := (k : Fin n) × (G.pa k → Bool)

/-- The coin used by node `k` when the net is in state `x`. -/
def Net.coin (x : State n) (k : Fin n) : G.Coin := ⟨k, fun i => x i⟩

/-- Joint probability of the state `x`. -/
def Net.P (θ : G.Coin → ℝ) (x : State n) : ℝ := ∏ k, bit (θ (G.coin x k)) (x k)

/-- Probability that coin `c` is used: its node's parents are in the state named by `c`. -/
def Net.reach (θ : G.Coin → ℝ) (c : G.Coin) : ℝ :=
  ∑ x : State n, if G.coin x c.1 = c then G.P θ x else 0

/-- Square root of the determinant of the Fisher metric. -/
def Net.density (θ : G.Coin → ℝ) : ℝ := ∏ c, √(G.reach θ c / (θ c * (1 - θ c)))

/-- Information volume. -/
def Net.volume : ℝ := ∫ θ in Set.univ.pi (fun _ : G.Coin => Set.Ioo (0:ℝ) 1), G.density θ

def Net.a (i : Fin n) : ℝ :=
  -1 + ∑ k with i ∈ G.pa k, (2:ℝ) ^ (((G.pa k).card : ℝ) - (G.pa i).card - 1)

/-- The closed-form lower bound. -/
def Net.lower : ℝ := ∏ i, B (G.a i) ^ (2 ^ (G.pa i).card)

/-! ### One coin -/

abbrev μ₀ : Measure ℝ := volume.restrict (Set.Ioo (0:ℝ) 1)

lemma ae_mem : ∀ᵐ t ∂μ₀, t ∈ Set.Ioo (0:ℝ) 1 := ae_restrict_mem measurableSet_Ioo

lemma integrable_pow {s : ℝ} (hs : -1 < s) : Integrable (fun t : ℝ => (t * (1 - t)) ^ s) μ₀ := by
  have h1 : IntegrableOn (fun t : ℝ => t ^ s) (Set.Ioo 0 1) := by
    have := intervalIntegral.intervalIntegrable_rpow' (a := 0) (b := 1) hs
    rw [intervalIntegrable_iff_integrableOn_Ioo_of_le zero_le_one] at this
    exact this
  have h2 : IntegrableOn (fun t : ℝ => (1 - t) ^ s) (Set.Ioo 0 1) := by
    have := (intervalIntegral.intervalIntegrable_rpow' (a := 0) (b := 1) hs).comp_sub_left 1
    simp only [sub_zero, sub_self] at this
    have := this.symm
    rw [intervalIntegrable_iff_integrableOn_Ioo_of_le zero_le_one] at this
    exact this
  rcases le_or_gt 0 s with h0 | h0
  · refine Integrable.mono' (integrable_const (1:ℝ)) (Measurable.aestronglyMeasurable (by fun_prop)) ?_
    filter_upwards [ae_mem] with t ht
    have h3 : 0 ≤ t * (1 - t) := mul_nonneg ht.1.le (by linarith [ht.2])
    rw [Real.norm_of_nonneg (Real.rpow_nonneg h3 _)]
    exact Real.rpow_le_one h3 (by nlinarith [ht.1, ht.2]) h0
  · refine Integrable.mono' ((h1.add h2).const_mul ((1/2:ℝ) ^ s)) (Measurable.aestronglyMeasurable (by fun_prop)) ?_
    filter_upwards [ae_mem] with t ht
    have ht1 : 0 < 1 - t := by linarith [ht.2]
    rw [Real.norm_of_nonneg (Real.rpow_nonneg (mul_nonneg ht.1.le ht1.le) _),
      Real.mul_rpow ht.1.le ht1.le]
    have hp1 := Real.rpow_nonneg ht.1.le s
    have hp2 := Real.rpow_nonneg ht1.le s
    have hc : 0 ≤ (1/2:ℝ) ^ s := by positivity
    simp only [Pi.add_apply]
    rcases le_total (1/2) t with h | h
    · have : t ^ s ≤ (1/2:ℝ) ^ s := Real.rpow_le_rpow_of_nonpos (by norm_num) h h0.le
      nlinarith [mul_le_mul_of_nonneg_right this hp2, mul_nonneg hc hp1]
    · have : (1 - t) ^ s ≤ (1/2:ℝ) ^ s := Real.rpow_le_rpow_of_nonpos (by norm_num) (by linarith) h0.le
      nlinarith [mul_le_mul_of_nonneg_left this hp1, mul_nonneg hc hp2]

lemma integrable_pow_log {s : ℝ} (hs : -1/2 ≤ s) :
    Integrable (fun t : ℝ => (t * (1 - t)) ^ s * Real.log t) μ₀ := by
  refine Integrable.mono' ((integrable_pow (s := s - 1/4) (by linarith)).const_mul 4)
    (Measurable.aestronglyMeasurable (by fun_prop)) ?_
  filter_upwards [ae_mem] with t ht
  have ht1 : 0 < 1 - t := by linarith [ht.2]
  have hp : 0 < t * (1 - t) := mul_pos ht.1 ht1
  have hl : |Real.log t * t ^ (1/4:ℝ)| < 1 / (1/4) :=
    Real.abs_log_mul_self_rpow_lt t (1/4) ht.1 ht.2.le (by norm_num)
  have h4 : 0 < t ^ (1/4:ℝ) := Real.rpow_pos_of_pos ht.1 _
  rw [abs_mul, abs_of_pos h4] at hl
  have h5 : (t * (1 - t)) ^ (1/4:ℝ) ≤ t ^ (1/4:ℝ) :=
    Real.rpow_le_rpow hp.le (by nlinarith [ht.1, ht.2]) (by norm_num)
  have h6 : |Real.log t| * (t * (1 - t)) ^ (1/4:ℝ) ≤ 4 := by
    nlinarith [abs_nonneg (Real.log t), mul_le_mul_of_nonneg_left h5 (abs_nonneg (Real.log t))]
  have h7 : (t * (1 - t)) ^ s = (t * (1 - t)) ^ (s - 1/4) * (t * (1 - t)) ^ (1/4:ℝ) := by
    rw [← Real.rpow_add hp]; congr 1; ring
  rw [norm_mul, Real.norm_of_nonneg (Real.rpow_nonneg hp.le _), Real.norm_eq_abs, h7]
  have h8 := Real.rpow_nonneg hp.le (s - 1/4)
  nlinarith [mul_le_mul_of_nonneg_left h6 h8]

lemma flip_integral (f : ℝ → ℝ) : ∫ t, f (1 - t) ∂μ₀ = ∫ t, f t ∂μ₀ := by
  have h := intervalIntegral.integral_comp_sub_left (a := 0) (b := 1) f 1
  simp only [sub_self, sub_zero] at h
  rwa [intervalIntegral.integral_of_le zero_le_one, intervalIntegral.integral_of_le zero_le_one,
    integral_Ioc_eq_integral_Ioo, integral_Ioc_eq_integral_Ioo] at h

lemma flip_integrable {f : ℝ → ℝ} (hf : Integrable f μ₀) : Integrable (fun t => f (1 - t)) μ₀ := by
  have h : IntervalIntegrable f volume 0 1 := by
    rw [intervalIntegrable_iff_integrableOn_Ioo_of_le zero_le_one]; exact hf
  have := (h.comp_sub_left 1).symm
  simp only [sub_zero, sub_self] at this
  rw [intervalIntegrable_iff_integrableOn_Ioo_of_le zero_le_one] at this
  exact this

lemma B_pos {r : ℝ} (hr : -2 < r) : 0 < B r := by
  unfold B
  rw [setIntegral_pos_iff_support_of_nonneg_ae]
  · have : Set.Ioo (0:ℝ) 1 ⊆ Function.support (fun t : ℝ => (t * (1 - t)) ^ (r / 2)) := by
      intro t ht
      exact (Real.rpow_pos_of_pos (mul_pos ht.1 (by linarith [ht.2])) _).ne'
    rw [Set.inter_eq_right.2 this]; simp
  · filter_upwards [ae_mem] with t ht
    exact Real.rpow_nonneg (mul_nonneg ht.1.le (by linarith [ht.2])) _
  · exact integrable_pow (by linarith)

/-- Mean of `log t` under the density `(t(1-t))^(r/2)`. -/
def ell (r : ℝ) : ℝ := (∫ t, (t * (1 - t)) ^ (r / 2) * Real.log t ∂μ₀) / B r

lemma integrable_log_bit {r : ℝ} (hr : -1 ≤ r) (b : Bool) :
    Integrable (fun t : ℝ => (t * (1 - t)) ^ (r / 2) * Real.log (bit t b)) μ₀ := by
  cases b
  · have := flip_integrable (integrable_pow_log (s := r / 2) (by linarith))
    refine this.congr (Filter.Eventually.of_forall fun t => ?_)
    simp only [bit]; norm_num; left; congr 1; ring
  · simpa [bit] using integrable_pow_log (s := r / 2) (by linarith)

lemma integral_log_bit {r : ℝ} (hr : -1 ≤ r) (b : Bool) :
    ∫ t, (t * (1 - t)) ^ (r / 2) * Real.log (bit t b) ∂μ₀ = ell r * B r := by
  have h0 : ell r * B r = ∫ t, (t * (1 - t)) ^ (r / 2) * Real.log t ∂μ₀ :=
    div_mul_cancel₀ _ (B_pos (by linarith)).ne'
  rw [h0]
  cases b
  · rw [← flip_integral (fun t => (t * (1 - t)) ^ (r / 2) * Real.log t)]
    refine integral_congr_ae (Filter.Eventually.of_forall fun t => ?_)
    simp only [bit]; norm_num; left; congr 1; ring
  · simp [bit]

/-! ### Weights over states -/

/-- If the `k`-th factor looks only at the nodes up to `k` and its two answers add to one, the
products add to one. -/
lemma sum_prod_one (c : Fin n → State n → ℝ)
    (hdep : ∀ k x y, (∀ i ≤ k, x i = y i) → c k x = c k y)
    (hsum : ∀ k x, c k (Function.update x k true) + c k (Function.update x k false) = 1) :
    ∑ x, ∏ k, c k x = 1 := by
  have key : ∀ m : ℕ, m ≤ n →
      (2:ℝ) ^ m * ∑ x : State n, ∏ k ∈ univ.filter (fun k : Fin n => k.val < m), c k x = 2 ^ n := by
    intro m
    induction m with
    | zero => intro _; simp
    | succ m ih =>
      intro hm
      have hm' : m < n := hm
      let j : Fin n := ⟨m, hm'⟩
      let F : State n → ℝ := fun x => ∏ k ∈ univ.filter (fun k : Fin n => k.val < m), c k x
      have hF : ∀ x b, F (Function.update x j b) = F x := by
        intro x b
        refine prod_congr rfl fun k hk => hdep k _ _ fun i hi => ?_
        have hk' : k.val < m := by simpa using hk
        have hne : i ≠ j := by
          intro h
          have h1 : i.val ≤ k.val := hi
          have h2 : i.val = m := by rw [h]
          omega
        simp [Function.update_of_ne hne]
      have hs : (univ.filter fun k : Fin n => k.val < m + 1)
          = insert j (univ.filter fun k : Fin n => k.val < m) := by
        ext k; simp only [mem_filter, mem_univ, true_and, mem_insert, Fin.ext_iff, j]; omega
      have hprod : ∀ x, ∏ k ∈ univ.filter (fun k : Fin n => k.val < m + 1), c k x = c j x * F x := by
        intro x; rw [hs, prod_insert (by simp [j])]
      let σ : State n ≃ State n :=
        { toFun := fun x => Function.update x j (!x j)
          invFun := fun x => Function.update x j (!x j)
          left_inv := by intro x; simp
          right_inv := by intro x; simp }
      have hpair : ∀ x, c j x + c j (σ x) = 1 := by
        intro x
        have h := hsum j x
        have hx : Function.update x j (x j) = x := Function.update_eq_self j x
        change c j x + c j (Function.update x j (!x j)) = 1
        cases hb : x j
        · rw [hb] at hx; rw [hx] at h; simp only [Bool.not_false]; linarith
        · rw [hb] at hx; rw [hx] at h; simp only [Bool.not_true]; linarith
      have h2 : 2 * ∑ x, c j x * F x = ∑ x, F x := by
        have h3 : ∑ x, c j x * F x = ∑ x, c j (σ x) * F x := by
          rw [← Equiv.sum_comp σ]
          refine sum_congr rfl fun x _ => ?_
          rw [show F (σ x) = F x from hF x _]
        calc 2 * ∑ x, c j x * F x = ∑ x, c j x * F x + ∑ x, c j (σ x) * F x := by rw [← h3]; ring
          _ = ∑ x, F x := by
              rw [← sum_add_distrib]
              exact sum_congr rfl fun x _ => by rw [← add_mul, hpair, one_mul]
      simp_rw [hprod]
      rw [pow_succ, mul_assoc, h2]
      exact ih hm'.le
  have h := key n le_rfl
  have hall : (univ.filter fun k : Fin n => k.val < n) = univ := by ext k; simp
  rw [hall] at h
  have h2 : (2:ℝ) ^ n ≠ 0 := by positivity
  exact mul_left_cancel₀ h2 (by rw [h, mul_one])

/-- Set the nodes of `A` by hand to their values in `s`; every other node tosses its coin. -/
def Net.W (A : Finset (Fin n)) (s : State n) (θ : G.Coin → ℝ) (x : State n) : ℝ :=
  ∏ k, if k ∈ A then (if x k = s k then 1 else 0) else bit (θ (G.coin x k)) (x k)

lemma Net.coin_congr {x y : State n} {k : Fin n} (h : ∀ i ∈ G.pa k, x i = y i) :
    G.coin x k = G.coin y k := by
  unfold Net.coin; congr 1; funext i; exact h i i.2

lemma Net.coin_eq_iff {x y : State n} {k : Fin n} :
    G.coin x k = G.coin y k ↔ ∀ i ∈ G.pa k, x i = y i := by
  refine ⟨fun h i hi => ?_, G.coin_congr⟩
  unfold Net.coin at h
  have h' := eq_of_heq (Sigma.mk.inj h).2
  exact congrFun h' ⟨i, hi⟩

lemma Net.sum_W (A : Finset (Fin n)) (s : State n) (θ : G.Coin → ℝ) : ∑ x, G.W A s θ x = 1 := by
  refine sum_prod_one
    (fun k x => if k ∈ A then (if x k = s k then 1 else 0) else bit (θ (G.coin x k)) (x k)) ?_ ?_
  · intro k x y h
    have h1 : x k = y k := h k le_rfl
    have h2 : G.coin x k = G.coin y k := G.coin_congr fun i hi => h i (G.lt hi).le
    simp only [h1, h2]
  · intro k x
    have h2 : ∀ b, G.coin (Function.update x k b) k = G.coin x k := fun b =>
      G.coin_congr fun i hi => Function.update_of_ne (G.lt hi).ne _ _
    by_cases hk : k ∈ A
    · cases h : s k <;> simp [hk]
    · simp only [hk, ite_false, h2, Function.update_self, bit]; norm_num

lemma bit_pos {t : ℝ} (ht : t ∈ Set.Ioo (0:ℝ) 1) (b : Bool) : 0 < bit t b := by
  cases b <;> simp only [bit]
  · norm_num; exact ht.2
  · simpa using ht.1

lemma bit_le_one {t : ℝ} (ht : t ∈ Set.Ioo (0:ℝ) 1) (b : Bool) : bit t b ≤ 1 := by
  cases b <;> simp only [bit]
  · norm_num; exact ht.1.le
  · simpa using ht.2.le

lemma Net.W_nonneg (A : Finset (Fin n)) (s : State n) {θ : G.Coin → ℝ}
    (hθ : ∀ c, θ c ∈ Set.Ioo (0:ℝ) 1) (x : State n) : 0 ≤ G.W A s θ x := by
  refine prod_nonneg fun k _ => ?_
  split_ifs
  · exact zero_le_one
  · exact le_rfl
  · exact (bit_pos (hθ _) _).le

/-- A state that puts the parents of `c.1` in the state named by `c`. -/
def Net.rep (c : G.Coin) : State n := fun i => if h : i ∈ G.pa c.1 then c.2 ⟨i, h⟩ else false

lemma Net.coin_rep (c : G.Coin) : G.coin (G.rep c) c.1 = c := by
  obtain ⟨k, s⟩ := c
  unfold Net.coin Net.rep
  congr 1; funext i; simp

/-- The coins used by the parents themselves, split off from the joint probability. -/
lemma Net.reach_eq (θ : G.Coin → ℝ) (c : G.Coin) :
    G.reach θ c = ∑ x, G.W (G.pa c.1) (G.rep c) θ x *
      ∏ i ∈ G.pa c.1, bit (θ (G.coin x i)) (x i) := by
  refine sum_congr rfl fun x _ => ?_
  have hiff : G.coin x c.1 = c ↔ ∀ i ∈ G.pa c.1, x i = G.rep c i := by
    conv_lhs => rw [← G.coin_rep c]
    exact G.coin_eq_iff
  split_ifs with h
  · have h' := hiff.1 h
    unfold Net.P Net.W
    rw [← Finset.prod_ite_mem_eq (G.pa c.1) (fun i => bit (θ (G.coin x i)) (x i)), ← prod_mul_distrib]
    refine prod_congr rfl fun k _ => ?_
    by_cases hk : k ∈ G.pa c.1
    · simp [hk, h' k hk]
    · simp [hk]
  · have h' : ∃ i ∈ G.pa c.1, x i ≠ G.rep c i := by
      by_contra hc; push Not at hc; exact h (hiff.2 hc)
    obtain ⟨i, hi, hne⟩ := h'
    have : G.W (G.pa c.1) (G.rep c) θ x = 0 := by
      refine prod_eq_zero (mem_univ i) ?_
      simp [hi, hne]
    rw [this, zero_mul]

/-- What the lower bound keeps of `log (reach c)`. -/
def Net.T (c : G.Coin) (θ : G.Coin → ℝ) : ℝ :=
  ∑ x, ∑ i ∈ G.pa c.1, G.W (G.pa c.1) (G.rep c) θ x * Real.log (bit (θ (G.coin x i)) (x i))

lemma Net.reach_pos {θ : G.Coin → ℝ} (hθ : ∀ c, θ c ∈ Set.Ioo (0:ℝ) 1) (c : G.Coin) :
    0 < G.reach θ c := by
  refine sum_pos' (fun x _ => ?_) ⟨G.rep c, mem_univ _, ?_⟩
  · split_ifs
    · exact prod_nonneg fun k _ => (bit_pos (hθ _) _).le
    · exact le_rfl
  · rw [ite_eq_left (G.coin_rep c)]
    exact prod_pos fun k _ => bit_pos (hθ _) _

lemma Net.reach_le_one {θ : G.Coin → ℝ} (hθ : ∀ c, θ c ∈ Set.Ioo (0:ℝ) 1) (c : G.Coin) :
    G.reach θ c ≤ 1 := by
  rw [G.reach_eq, ← G.sum_W (G.pa c.1) (G.rep c) θ]
  refine sum_le_sum fun x _ => mul_le_of_le_one_right (G.W_nonneg _ _ hθ x) ?_
  exact prod_le_one₀ (fun i _ => (bit_pos (hθ _) _).le) fun i _ => bit_le_one (hθ _) _

/-- Concavity of the logarithm. -/
lemma Net.T_le_log_reach {θ : G.Coin → ℝ} (hθ : ∀ c, θ c ∈ Set.Ioo (0:ℝ) 1) (c : G.Coin) :
    G.T c θ ≤ Real.log (G.reach θ c) := by
  have hY : ∀ x : State n, 0 < ∏ i ∈ G.pa c.1, bit (θ (G.coin x i)) (x i) :=
    fun x => prod_pos fun i _ => bit_pos (hθ _) _
  have h := strictConcaveOn_log_Ioi.concaveOn.le_map_sum (t := univ)
    (w := fun x => G.W (G.pa c.1) (G.rep c) θ x)
    (p := fun x => ∏ i ∈ G.pa c.1, bit (θ (G.coin x i)) (x i))
    (fun x _ => G.W_nonneg _ _ hθ x) (G.sum_W _ _ θ) (fun x _ => hY x)
  simp only [smul_eq_mul] at h
  rw [G.reach_eq]
  refine le_trans (le_of_eq ?_) h
  refine sum_congr rfl fun x _ => ?_
  rw [Real.log_prod (fun i _ => (bit_pos (hθ _) _).ne'), mul_sum]

/-! ### The product density that gives the lower bound -/

abbrev Net.μ : Measure (G.Coin → ℝ) := Measure.pi fun _ : G.Coin => μ₀

lemma Net.ae_cube : ∀ᵐ θ ∂G.μ, ∀ c, θ c ∈ Set.Ioo (0:ℝ) 1 := by
  rw [ae_all_iff]
  intro c
  exact (Measure.tendsto_eval_ae_ae (μ := fun _ : G.Coin => μ₀) (i := c)).eventually ae_mem

lemma Net.volume_eq : G.volume = ∫ θ, G.density θ ∂G.μ := by
  unfold Net.volume Net.μ μ₀
  rw [← Measure.restrict_pi_pi, volume_pi]

def Net.ref (θ : G.Coin → ℝ) : ℝ := ∏ c, (θ c * (1 - θ c)) ^ (G.a c.1 / 2)

lemma Net.neg_one_le_a (i : Fin n) : -1 ≤ G.a i := by
  unfold Net.a
  have : 0 ≤ ∑ k with i ∈ G.pa k, (2:ℝ) ^ (((G.pa k).card : ℝ) - (G.pa i).card - 1) :=
    sum_nonneg fun k _ => by positivity
  linarith

/-- In a product of one-coin functions, multiplying one factor by `f` multiplies the integral by
the mean of `f` for that coin. -/
lemma Net.integral_one (φ : G.Coin → ℝ → ℝ) (hφ : ∀ c, Integrable (φ c) μ₀) (c₀ : G.Coin)
    (f : ℝ → ℝ) (hf : Integrable (fun t => φ c₀ t * f t) μ₀) (l : ℝ)
    (hl : ∫ t, φ c₀ t * f t ∂μ₀ = l * ∫ t, φ c₀ t ∂μ₀) :
    Integrable (fun θ : G.Coin → ℝ => (∏ c, φ c (θ c)) * f (θ c₀)) G.μ ∧
      ∫ θ, (∏ c, φ c (θ c)) * f (θ c₀) ∂G.μ = l * ∫ θ, ∏ c, φ c (θ c) ∂G.μ := by
  classical
  let φ' : G.Coin → ℝ → ℝ := Function.update φ c₀ (fun t => φ c₀ t * f t)
  have he : (fun θ : G.Coin → ℝ => (∏ c, φ c (θ c)) * f (θ c₀)) = fun θ => ∏ c, φ' c (θ c) := by
    funext θ
    rw [← mul_prod_erase univ _ (mem_univ c₀), ← mul_prod_erase univ (fun c => φ' c (θ c)) (mem_univ c₀)]
    have h1 : φ' c₀ (θ c₀) = φ c₀ (θ c₀) * f (θ c₀) := by simp [φ']
    have h2 : ∏ c ∈ univ.erase c₀, φ' c (θ c) = ∏ c ∈ univ.erase c₀, φ c (θ c) :=
      prod_congr rfl fun c hc => by simp [φ', Function.update_of_ne (ne_of_mem_erase hc)]
    rw [h1, h2]; ring
  have hφ' : ∀ c, Integrable (φ' c) μ₀ := by
    intro c
    by_cases h : c = c₀
    · subst h; simpa [φ'] using hf
    · simpa [φ', Function.update_of_ne h] using hφ c
  constructor
  · rw [he]; exact Integrable.fintype_prod hφ'
  · rw [he, integral_fintype_prod_eq_prod, integral_fintype_prod_eq_prod,
      ← mul_prod_erase univ _ (mem_univ c₀), ← mul_prod_erase univ (fun c => ∫ t, φ c t ∂μ₀) (mem_univ c₀)]
    have h1 : ∫ t, φ' c₀ t ∂μ₀ = l * ∫ t, φ c₀ t ∂μ₀ := by simpa [φ'] using hl
    have h2 : ∏ c ∈ univ.erase c₀, ∫ t, φ' c t ∂μ₀ = ∏ c ∈ univ.erase c₀, ∫ t, φ c t ∂μ₀ :=
      prod_congr rfl fun c hc => by simp [φ', Function.update_of_ne (ne_of_mem_erase hc)]
    rw [h1, h2]; ring

lemma Net.integrable_q (c : G.Coin) :
    Integrable (fun t : ℝ => (t * (1 - t)) ^ (G.a c.1 / 2)) μ₀ :=
  integrable_pow (by linarith [G.neg_one_le_a c.1])

lemma Net.integrable_ref : Integrable G.ref G.μ :=
  Integrable.fintype_prod (f := fun (c : G.Coin) (t : ℝ) => (t * (1 - t)) ^ (G.a c.1 / 2)) G.integrable_q

lemma Net.integral_ref : ∫ θ, G.ref θ ∂G.μ = G.lower := by
  unfold Net.ref Net.lower
  rw [integral_fintype_prod_eq_prod (f := fun (c : G.Coin) (t : ℝ) => (t * (1 - t)) ^ (G.a c.1 / 2)),
    Fintype.prod_sigma]
  refine prod_congr rfl fun k _ => ?_
  simp only [prod_const, B]
  congr 1
  simp

/-- One factor of `ref * W`. -/
def Net.φ (A : Finset (Fin n)) (x : State n) (c : G.Coin) (t : ℝ) : ℝ :=
  (t * (1 - t)) ^ (G.a c.1 / 2) * (if c.1 ∉ A ∧ c = G.coin x c.1 then bit t (x c.1) else 1)

def κ (A : Finset (Fin n)) (s x : State n) : ℝ :=
  ∏ k, if k ∈ A then (if x k = s k then 1 else 0) else 1

lemma Net.ref_mul_W (A : Finset (Fin n)) (s x : State n) (θ : G.Coin → ℝ) :
    G.ref θ * G.W A s θ x = κ A s x * ∏ c, G.φ A x c (θ c) := by
  have h : ∏ c : G.Coin, (if c.1 ∉ A ∧ c = G.coin x c.1 then bit (θ c) (x c.1) else 1)
      = ∏ k, if k ∈ A then 1 else bit (θ (G.coin x k)) (x k) := by
    rw [Fintype.prod_sigma]
    refine prod_congr rfl fun k _ => ?_
    by_cases hk : k ∈ A
    · simp [hk]
    · rw [ite_eq_right hk, prod_eq_single (fun i : G.pa k => x i)]
      · simp [hk, Net.coin]
      · intro s' _ hs'
        have : ¬ ((⟨k, s'⟩ : G.Coin) = G.coin x k) := by
          intro h; exact hs' (eq_of_heq (Sigma.mk.inj h).2)
        simp [this]
      · simp
  unfold Net.φ Net.ref
  rw [prod_mul_distrib, h, mul_left_comm]
  congr 1
  unfold κ Net.W
  rw [← prod_mul_distrib]
  refine prod_congr rfl fun k _ => ?_
  split_ifs <;> simp

lemma Net.integrable_φ (A : Finset (Fin n)) (x : State n) (c : G.Coin) :
    Integrable (G.φ A x c) μ₀ := by
  unfold Net.φ
  by_cases h : c.1 ∉ A ∧ c = G.coin x c.1
  · simp only [ite_eq_left h]
    refine Integrable.mono' (G.integrable_q c) ?_ ?_
    · have : Measurable fun t : ℝ => bit t (x c.1) := by
        cases x c.1 <;> simp only [bit] <;> norm_num <;> fun_prop
      exact (by fun_prop : Measurable fun t : ℝ => (t * (1 - t)) ^ (G.a c.1 / 2)).mul this
        |>.aestronglyMeasurable
    · filter_upwards [ae_mem] with t ht
      have h1 := Real.rpow_nonneg (mul_nonneg ht.1.le (by linarith [ht.2] : 0 ≤ 1 - t)) (G.a c.1 / 2)
      rw [Real.norm_of_nonneg (mul_nonneg h1 (bit_pos ht _).le)]
      exact mul_le_of_le_one_right h1 (bit_le_one ht _)
  · simp only [ite_eq_right h, mul_one]; exact G.integrable_q c

/-- The mean of `ref * W * log` for a coin of a node set by hand. -/
lemma Net.term (A : Finset (Fin n)) (s x : State n) {i : Fin n} (hi : i ∈ A) :
    Integrable (fun θ => G.ref θ * (G.W A s θ x * Real.log (bit (θ (G.coin x i)) (x i)))) G.μ ∧
    ∫ θ, G.ref θ * (G.W A s θ x * Real.log (bit (θ (G.coin x i)) (x i))) ∂G.μ
      = ell (G.a i) * ∫ θ, G.ref θ * G.W A s θ x ∂G.μ := by
  have hφ : ∀ t, G.φ A x (G.coin x i) t = (t * (1 - t)) ^ (G.a i / 2) := by
    intro t; unfold Net.φ; simp [Net.coin, hi]
  have h := G.integral_one (G.φ A x) (G.integrable_φ A x) (G.coin x i)
    (fun t => Real.log (bit t (x i)))
    (by simp only [hφ]; exact integrable_log_bit (G.neg_one_le_a i) _) (ell (G.a i))
    (by simp only [hφ]; exact integral_log_bit (G.neg_one_le_a i) _)
  have he : ∀ θ, G.ref θ * (G.W A s θ x * Real.log (bit (θ (G.coin x i)) (x i)))
      = κ A s x * ((∏ c, G.φ A x c (θ c)) * Real.log (bit (θ (G.coin x i)) (x i))) := by
    intro θ; rw [← mul_assoc, G.ref_mul_W, mul_assoc]
  simp only [he, G.ref_mul_W]
  refine ⟨h.1.const_mul _, ?_⟩
  rw [integral_const_mul, integral_const_mul, h.2]; ring

lemma Net.integrable_ref_W (A : Finset (Fin n)) (s x : State n) :
    Integrable (fun θ => G.ref θ * G.W A s θ x) G.μ := by
  simp only [G.ref_mul_W]
  exact (Integrable.fintype_prod (G.integrable_φ A x)).const_mul _

lemma Net.integral_ref_T (c : G.Coin) :
    Integrable (fun θ => G.ref θ * G.T c θ) G.μ ∧
    ∫ θ, G.ref θ * G.T c θ ∂G.μ = (∑ i ∈ G.pa c.1, ell (G.a i)) * G.lower := by
  have he : ∀ θ, G.ref θ * G.T c θ = ∑ x, ∑ i ∈ G.pa c.1,
      G.ref θ * (G.W (G.pa c.1) (G.rep c) θ x * Real.log (bit (θ (G.coin x i)) (x i))) := by
    intro θ; unfold Net.T; simp only [mul_sum]
  simp only [he]
  refine ⟨integrable_finsetSum _ fun x _ => integrable_finsetSum _ fun i hi =>
    (G.term _ (G.rep c) x hi).1, ?_⟩
  rw [integral_finsetSum _ fun x _ => integrable_finsetSum _ fun i hi => (G.term _ (G.rep c) x hi).1]
  have h1 : ∀ x : State n, ∫ θ, ∑ i ∈ G.pa c.1,
      G.ref θ * (G.W (G.pa c.1) (G.rep c) θ x * Real.log (bit (θ (G.coin x i)) (x i))) ∂G.μ
      = (∑ i ∈ G.pa c.1, ell (G.a i)) * ∫ θ, G.ref θ * G.W (G.pa c.1) (G.rep c) θ x ∂G.μ := by
    intro x
    rw [integral_finsetSum _ fun i hi => (G.term _ (G.rep c) x hi).1, sum_mul]
    exact sum_congr rfl fun i hi => (G.term _ (G.rep c) x hi).2
  simp only [h1]
  rw [← mul_sum, ← integral_finsetSum _ fun x _ => G.integrable_ref_W _ _ x]
  congr 1
  simp only [← mul_sum, G.sum_W, mul_one]
  exact G.integral_ref

lemma Net.integral_ref_log (c : G.Coin) :
    Integrable (fun θ => G.ref θ * Real.log (θ c * (1 - θ c))) G.μ ∧
    ∫ θ, G.ref θ * Real.log (θ c * (1 - θ c)) ∂G.μ = 2 * ell (G.a c.1) * G.lower := by
  have hae : ∀ᵐ t ∂μ₀, (t * (1 - t)) ^ (G.a c.1 / 2) * Real.log (bit t true)
      + (t * (1 - t)) ^ (G.a c.1 / 2) * Real.log (bit t false)
      = (t * (1 - t)) ^ (G.a c.1 / 2) * Real.log (t * (1 - t)) := by
    filter_upwards [ae_mem] with t ht
    rw [Real.log_mul ht.1.ne' (by linarith [ht.2] : (0:ℝ) < 1 - t).ne']
    simp only [bit]; norm_num; ring
  have h1 := integrable_log_bit (G.neg_one_le_a c.1) true
  have h2 := integrable_log_bit (G.neg_one_le_a c.1) false
  have h := G.integral_one (fun c t => (t * (1 - t)) ^ (G.a c.1 / 2)) G.integrable_q c
    (fun t => Real.log (t * (1 - t))) ((h1.add h2).congr hae) (2 * ell (G.a c.1)) (by
      rw [← integral_congr_ae hae, integral_add h1 h2, integral_log_bit (G.neg_one_le_a c.1),
        integral_log_bit (G.neg_one_le_a c.1)]
      unfold B; ring)
  refine ⟨h.1, ?_⟩
  rw [← G.integral_ref]; exact h.2

/-! ### Counting -/

lemma Net.count (l : Fin n → ℝ) :
    ∑ c : G.Coin, 1 / 2 * ∑ i ∈ G.pa c.1, l i = ∑ c : G.Coin, (G.a c.1 + 1) / 2 * (2 * l c.1) := by
  rw [Fintype.sum_sigma, Fintype.sum_sigma]
  simp only [sum_const, card_univ, Fintype.card_fun, Fintype.card_bool, Fintype.card_coe, nsmul_eq_mul,
    Nat.cast_pow, Nat.cast_ofNat]
  have h1 : ∀ i, G.a i + 1 = ∑ k with i ∈ G.pa k, (2:ℝ) ^ (((G.pa k).card : ℝ) - (G.pa i).card - 1) := by
    intro i; unfold Net.a; ring
  have h2 : ∀ i k, (2:ℝ) ^ (G.pa i).card * (2:ℝ) ^ (((G.pa k).card : ℝ) - (G.pa i).card - 1)
      = 2 ^ (G.pa k).card * (1/2) := by
    intro i k
    rw [← Real.rpow_natCast, ← Real.rpow_add two_pos, ← Real.rpow_natCast,
      show ((G.pa i).card : ℝ) + (((G.pa k).card : ℝ) - (G.pa i).card - 1) = (G.pa k).card - 1 by ring,
      Real.rpow_sub two_pos, Real.rpow_one]
    ring
  calc ∑ k, (2:ℝ) ^ (G.pa k).card * (1 / 2 * ∑ i ∈ G.pa k, l i)
      = ∑ k, ∑ i ∈ G.pa k, (2:ℝ) ^ (G.pa k).card * (1/2) * l i := by
        refine sum_congr rfl fun k _ => ?_
        rw [← mul_assoc, mul_sum]
    _ = ∑ i, ∑ k with i ∈ G.pa k, (2:ℝ) ^ (G.pa k).card * (1/2) * l i := by
        refine sum_comm' ?_
        simp
    _ = ∑ i, (2:ℝ) ^ (G.pa i).card * ((G.a i + 1) / 2 * (2 * l i)) := by
        refine sum_congr rfl fun i _ => ?_
        rw [h1, show ∀ S : ℝ, (2:ℝ) ^ (G.pa i).card * (S / 2 * (2 * l i)) = (2:ℝ) ^ (G.pa i).card * S * l i
          from fun S => by ring, mul_sum, sum_mul]
        exact sum_congr rfl fun k _ => by rw [h2]

/-! ### The theorem -/

/-- The exponent after concavity. -/
def Net.h (θ : G.Coin → ℝ) : ℝ :=
  ∑ c, 1 / 2 * G.T c θ - ∑ c : G.Coin, (G.a c.1 + 1) / 2 * Real.log (θ c * (1 - θ c))

lemma Net.ref_le_density {θ : G.Coin → ℝ} (hθ : ∀ c, θ c ∈ Set.Ioo (0:ℝ) 1) :
    G.ref θ * (1 + G.h θ) ≤ G.density θ := by
  have hρ : ∀ c, 0 < θ c * (1 - θ c) := fun c => mul_pos (hθ c).1 (by linarith [(hθ c).2])
  have h1 : G.density θ = G.ref θ * Real.exp
      (∑ c, 1 / 2 * Real.log (G.reach θ c) - ∑ c : G.Coin, (G.a c.1 + 1) / 2 * Real.log (θ c * (1 - θ c))) := by
    unfold Net.density Net.ref
    rw [← sum_sub_distrib, Real.exp_sum, ← prod_mul_distrib]
    refine prod_congr rfl fun c _ => ?_
    rw [Real.sqrt_eq_rpow, Real.rpow_def_of_pos (div_pos (G.reach_pos hθ c) (hρ c)),
      Real.rpow_def_of_pos (hρ c), ← Real.exp_add, Real.log_div (G.reach_pos hθ c).ne' (hρ c).ne']
    congr 1; ring
  have h2 : G.h θ ≤ ∑ c, 1 / 2 * Real.log (G.reach θ c)
      - ∑ c : G.Coin, (G.a c.1 + 1) / 2 * Real.log (θ c * (1 - θ c)) := by
    unfold Net.h
    refine sub_le_sub_right (sum_le_sum fun c _ => ?_) _
    exact mul_le_mul_of_nonneg_left (G.T_le_log_reach hθ c) (by norm_num)
  have h3 : 0 ≤ G.ref θ := prod_nonneg fun c _ => Real.rpow_nonneg (hρ c).le _
  rw [h1]
  refine mul_le_mul_of_nonneg_left ?_ h3
  linarith [Real.add_one_le_exp (∑ c, 1 / 2 * Real.log (G.reach θ c)
      - ∑ c : G.Coin, (G.a c.1 + 1) / 2 * Real.log (θ c * (1 - θ c)))]

lemma measurable_bit (b : Bool) : Measurable fun t : ℝ => bit t b := by
  cases b <;> simp only [bit] <;> norm_num <;> fun_prop

lemma Net.measurable_reach (c : G.Coin) : Measurable fun θ => G.reach θ c := by
  unfold Net.reach
  refine Finset.measurable_sum _ fun x _ => ?_
  split_ifs
  · unfold Net.P
    exact Finset.measurable_prod _ fun k _ => (measurable_bit _).comp (measurable_pi_apply _)
  · exact measurable_const

lemma Net.integrable_density : Integrable G.density G.μ := by
  have hdom : Integrable (fun θ : G.Coin → ℝ => ∏ c, (θ c * (1 - θ c)) ^ (-1/2 : ℝ)) G.μ :=
    Integrable.fintype_prod (f := fun (_ : G.Coin) (t : ℝ) => (t * (1 - t)) ^ (-1/2 : ℝ))
      fun _ => integrable_pow (by norm_num)
  refine hdom.mono' ?_ ?_
  · refine Measurable.aestronglyMeasurable ?_
    unfold Net.density
    refine Finset.measurable_prod _ fun c _ => ?_
    exact ((G.measurable_reach c).div (by fun_prop)).sqrt
  · filter_upwards [G.ae_cube] with θ hθ
    have hρ : ∀ c, 0 < θ c * (1 - θ c) := fun c => mul_pos (hθ c).1 (by linarith [(hθ c).2])
    unfold Net.density
    rw [Real.norm_of_nonneg (prod_nonneg fun c _ => Real.sqrt_nonneg _)]
    refine prod_le_prod₀ (fun c _ => Real.sqrt_nonneg _) fun c _ => ?_
    rw [show (-1/2:ℝ) = -(1/2) by norm_num, Real.rpow_neg (hρ c).le, ← Real.sqrt_eq_rpow, ← Real.sqrt_inv]
    refine Real.sqrt_le_sqrt ?_
    rw [div_eq_mul_inv]
    exact mul_le_of_le_one_left (inv_nonneg.2 (hρ c).le) (G.reach_le_one hθ c)

/-- **Lower bound for the volume of any bitnet** (Rodríguez 2004, eq. (33)–(34)). -/
theorem Net.lower_le_volume : G.lower ≤ G.volume := by
  have hT : ∀ c, Integrable (fun θ => 1 / 2 * (G.ref θ * G.T c θ)) G.μ :=
    fun c => (G.integral_ref_T c).1.const_mul _
  have hL : ∀ c : G.Coin, Integrable
      (fun θ => (G.a c.1 + 1) / 2 * (G.ref θ * Real.log (θ c * (1 - θ c)))) G.μ :=
    fun c => (G.integral_ref_log c).1.const_mul _
  have he : ∀ θ, G.ref θ * (1 + G.h θ) = G.ref θ + (∑ c, 1 / 2 * (G.ref θ * G.T c θ)
      - ∑ c : G.Coin, (G.a c.1 + 1) / 2 * (G.ref θ * Real.log (θ c * (1 - θ c)))) := by
    intro θ; unfold Net.h
    rw [mul_add, mul_one, mul_sub, mul_sum, mul_sum]
    congr 2 <;> exact sum_congr rfl fun c _ => by ring
  have hi1 := integrable_finsetSum univ fun c _ => hT c
  have hi2 := integrable_finsetSum univ fun c _ => hL c
  have hi12 : Integrable (fun θ => ∑ c, 1 / 2 * (G.ref θ * G.T c θ)
      - ∑ c : G.Coin, (G.a c.1 + 1) / 2 * (G.ref θ * Real.log (θ c * (1 - θ c)))) G.μ := hi1.sub hi2
  have hint : ∫ θ, G.ref θ * (1 + G.h θ) ∂G.μ = G.lower := by
    simp only [he]
    rw [integral_add G.integrable_ref hi12, integral_sub hi1 hi2, G.integral_ref,
      integral_finsetSum _ fun c _ => hT c, integral_finsetSum _ fun c _ => hL c]
    simp only [integral_const_mul, (G.integral_ref_T _).2, (G.integral_ref_log _).2]
    have := congrArg (· * G.lower) (G.count fun i => ell (G.a i))
    simp only [sum_mul] at this
    have h3 : ∑ c : G.Coin, 1 / 2 * ((∑ i ∈ G.pa c.1, ell (G.a i)) * G.lower)
        = ∑ c : G.Coin, (G.a c.1 + 1) / 2 * (2 * ell (G.a c.1) * G.lower) := by
      calc _ = ∑ c : G.Coin, 1 / 2 * (∑ i ∈ G.pa c.1, ell (G.a i)) * G.lower :=
            sum_congr rfl fun c _ => by ring
        _ = ∑ c : G.Coin, (G.a c.1 + 1) / 2 * (2 * ell (G.a c.1)) * G.lower := this
        _ = _ := sum_congr rfl fun c _ => by ring
    rw [h3]; ring
  rw [← hint, G.volume_eq]
  refine integral_mono_ae ?_ G.integrable_density ?_
  · simp only [he]; exact G.integrable_ref.add hi12
  · filter_upwards [G.ae_cube] with θ hθ using G.ref_le_density hθ

/-! ### The Gamma form of `B` -/

lemma B_eq_Gamma {r : ℝ} (hr : -2 < r) :
    B r = Real.Gamma (r / 2 + 1) ^ 2 / Real.Gamma (r + 2) := by
  have hp : 0 < r / 2 + 1 := by linarith
  have h := ProbabilityTheory.beta_eq_betaIntegralReal (r / 2 + 1) (r / 2 + 1) hp hp
  have h1 : (Complex.betaIntegral ((r / 2 + 1 : ℝ) : ℂ) ((r / 2 + 1 : ℝ) : ℂ)).re = B r := by
    unfold Complex.betaIntegral B
    rw [intervalIntegral.integral_of_le zero_le_one, integral_Ioc_eq_integral_Ioo]
    have h2 : ∫ t in Set.Ioo (0:ℝ) 1, ((t:ℂ) ^ (((r / 2 + 1 : ℝ) : ℂ) - 1)
        * (1 - (t:ℂ)) ^ (((r / 2 + 1 : ℝ) : ℂ) - 1))
        = ∫ t in Set.Ioo (0:ℝ) 1, (((t * (1 - t)) ^ (r / 2) : ℝ) : ℂ) := by
      refine setIntegral_congr_fun measurableSet_Ioo fun t ht => ?_
      have ht1 : 0 ≤ 1 - t := by linarith [ht.2]
      have he : (((r / 2 + 1 : ℝ) : ℂ) - 1) = ((r / 2 : ℝ) : ℂ) := by push_cast; ring
      simp only [he]
      rw [Real.mul_rpow ht.1.le ht1, Complex.ofReal_mul, Complex.ofReal_cpow ht.1.le,
        Complex.ofReal_cpow ht1]
      push_cast; ring
    rw [h2, integral_complex_ofReal, Complex.ofReal_re]
  rw [← h1, ← h, ProbabilityTheory.beta, sq]
  congr 2; ring

/-- The lower bound with Gamma functions only. -/
theorem Net.Gamma_lower_le_volume :
    ∏ i, (Real.Gamma (G.a i / 2 + 1) ^ 2 / Real.Gamma (G.a i + 2)) ^ (2 ^ (G.pa i).card) ≤ G.volume := by
  refine le_trans (le_of_eq ?_) G.lower_le_volume
  exact prod_congr rfl fun i _ => by rw [B_eq_Gamma (by linarith [G.neg_one_le_a i])]

/-! ### Equality for transitive nets -/

/-- Every parent set contains the parents of its members. -/
def Net.Transitive : Prop := ∀ k, ∀ i ∈ G.pa k, G.pa i ⊆ G.pa k

/-- In a transitive net the parents' state fixes the coins the parents use. -/
lemma Net.log_reach_of_transitive (hG : G.Transitive) {θ : G.Coin → ℝ}
    (hθ : ∀ c, θ c ∈ Set.Ioo (0:ℝ) 1) (s : State n) (k : Fin n) :
    Real.log (G.reach θ (G.coin s k)) = ∑ i ∈ G.pa k, Real.log (bit (θ (G.coin s i)) (s i)) := by
  have hrep : ∀ i ∈ G.pa k, G.rep (G.coin s k) i = s i := by
    intro i hi; unfold Net.rep; rw [dite_eq_left (show i ∈ G.pa (G.coin s k).1 from hi)]; rfl
  have h : G.reach θ (G.coin s k) = ∏ i ∈ G.pa k, bit (θ (G.coin s i)) (s i) := by
    rw [G.reach_eq]
    have h1 : ∀ x : State n, G.W (G.pa k) (G.rep (G.coin s k)) θ x * ∏ i ∈ G.pa k, bit (θ (G.coin x i)) (x i)
        = G.W (G.pa k) (G.rep (G.coin s k)) θ x * ∏ i ∈ G.pa k, bit (θ (G.coin s i)) (s i) := by
      intro x
      by_cases hx : ∀ i ∈ G.pa k, x i = s i
      · congr 1
        refine prod_congr rfl fun i hi => ?_
        rw [hx i hi, G.coin_congr fun j hj => hx j (hG k i hi hj)]
      · push Not at hx
        obtain ⟨i, hi, hne⟩ := hx
        have h0 : G.W (G.pa k) (G.rep (G.coin s k)) θ x = 0 := by
          refine prod_eq_zero (mem_univ i) ?_
          simp [hi, hrep i hi, hne]
        rw [h0, zero_mul, zero_mul]
    change ∑ x, G.W (G.pa k) (G.rep (G.coin s k)) θ x * ∏ i ∈ G.pa k, bit (θ (G.coin x i)) (x i) = _
    rw [sum_congr rfl fun x _ => h1 x, ← sum_mul, G.sum_W, one_mul]
  rw [h, Real.log_prod fun i _ => (bit_pos (hθ _) _).ne']

/-- Summing over all states counts each coin of node `k` equally often. -/
lemma Net.sum_coin (F : G.Coin → ℝ) (k : Fin n) :
    (2:ℝ) ^ (G.pa k).card * ∑ x : State n, F (G.coin x k) = 2 ^ n * ∑ s : G.pa k → Bool, F ⟨k, s⟩ := by
  classical
  let e := Equiv.piEquivPiSubtypeProd (fun i => i ∈ G.pa k) (fun _ : Fin n => Bool)
  have h1 : ∑ x : State n, F (G.coin x k)
      = ∑ p : (({i // i ∈ G.pa k} → Bool) × ({i // i ∉ G.pa k} → Bool)), F ⟨k, p.1⟩ :=
    Fintype.sum_equiv e _ _ fun x => rfl
  have hcard : Fintype.card {i // i ∉ G.pa k} + (G.pa k).card = n := by
    rw [Fintype.card_subtype_compl, Fintype.card_fin, Fintype.card_coe]
    have := card_le_univ (G.pa k); rw [Fintype.card_fin] at this; omega
  rw [h1, Fintype.sum_prod_type]
  simp only [sum_const, card_univ, Fintype.card_fun, Fintype.card_bool, nsmul_eq_mul, Nat.cast_pow,
    Nat.cast_ofNat]
  rw [← mul_sum, ← mul_assoc, ← pow_add, add_comm, hcard]

lemma Net.sum_log_bit {θ : G.Coin → ℝ} (hθ : ∀ c, θ c ∈ Set.Ioo (0:ℝ) 1) (i : Fin n) :
    ∑ x : State n, Real.log (bit (θ (G.coin x i)) (x i))
      = 1 / 2 * ∑ x : State n, Real.log (θ (G.coin x i) * (1 - θ (G.coin x i))) := by
  let σ : State n ≃ State n :=
    { toFun := fun x => Function.update x i (!x i)
      invFun := fun x => Function.update x i (!x i)
      left_inv := by intro x; simp
      right_inv := by intro x; simp }
  have hc : ∀ x, G.coin (σ x) i = G.coin x i := fun x =>
    G.coin_congr fun j hj => Function.update_of_ne (G.lt hj).ne _ _
  have hs : ∀ x, σ x i = !x i := fun x => by simp [σ]
  have h : ∑ x : State n, Real.log (bit (θ (G.coin x i)) (x i))
      = ∑ x : State n, Real.log (bit (θ (G.coin x i)) (!x i)) := by
    rw [← Equiv.sum_comp σ]; exact sum_congr rfl fun x _ => by rw [hc, hs]
  have h2 : ∀ x : State n, Real.log (bit (θ (G.coin x i)) (x i)) + Real.log (bit (θ (G.coin x i)) (!x i))
      = Real.log (θ (G.coin x i) * (1 - θ (G.coin x i))) := by
    intro x
    have ht := hθ (G.coin x i)
    rw [Real.log_mul ht.1.ne' (by linarith [ht.2] : (0:ℝ) < 1 - θ (G.coin x i)).ne']
    cases x i <;> simp [bit, add_comm]
  have h3 : ∑ x : State n, Real.log (θ (G.coin x i) * (1 - θ (G.coin x i)))
      = 2 * ∑ x : State n, Real.log (bit (θ (G.coin x i)) (x i)) := by
    rw [sum_congr rfl fun x _ => (h2 x).symm, sum_add_distrib, ← h]; ring
  rw [h3]; ring

lemma Net.count' (S : Fin n → ℝ) :
    ∑ k, ∑ i ∈ G.pa k, (2:ℝ) ^ (((G.pa k).card : ℝ) - (G.pa i).card - 1) * S i
      = ∑ i, (G.a i + 1) * S i := by
  rw [sum_comm' (t' := univ) (s' := fun i => univ.filter fun k => i ∈ G.pa k) (by simp)]
  refine sum_congr rfl fun i _ => ?_
  rw [← sum_mul]; unfold Net.a; ring

/-- **Equality for transitive nets**, in particular for complete nets and when no parent has parents. -/
theorem Net.volume_eq_lower (hG : G.Transitive) : G.volume = G.lower := by
  rw [G.volume_eq, ← G.integral_ref]
  refine integral_congr_ae ?_
  filter_upwards [G.ae_cube] with θ hθ
  have hρ : ∀ c, 0 < θ c * (1 - θ c) := fun c => mul_pos (hθ c).1 (by linarith [(hθ c).2])
  let r : G.Coin → ℝ := fun c => Real.log (θ c * (1 - θ c))
  let S : Fin n → ℝ := fun i => ∑ s : G.pa i → Bool, r ⟨i, s⟩
  have hn : (2:ℝ) ^ n ≠ 0 := by positivity
  -- sum of log reach over the coins of node k
  have hk : ∀ k, ∑ s : G.pa k → Bool, Real.log (G.reach θ ⟨k, s⟩)
      = ∑ i ∈ G.pa k, (2:ℝ) ^ (((G.pa k).card : ℝ) - (G.pa i).card - 1) * S i := by
    intro k
    have h1 := G.sum_coin (fun c => Real.log (G.reach θ c)) k
    have h2 : ∑ x : State n, Real.log (G.reach θ (G.coin x k))
        = ∑ i ∈ G.pa k, 1 / 2 * ∑ x : State n, r (G.coin x i) := by
      rw [sum_congr rfl fun x _ => G.log_reach_of_transitive hG hθ x k, sum_comm]
      exact sum_congr rfl fun i _ => G.sum_log_bit hθ i
    have h3 : ∀ i, ∑ x : State n, r (G.coin x i) = 2 ^ n * S i / 2 ^ (G.pa i).card := by
      intro i; rw [eq_div_iff (by positivity), mul_comm]; exact G.sum_coin r i
    apply mul_left_cancel₀ hn
    rw [← h1, h2, mul_sum, mul_sum]
    refine sum_congr rfl fun i _ => ?_
    rw [h3, Real.rpow_sub two_pos, Real.rpow_sub two_pos, Real.rpow_one, Real.rpow_natCast, Real.rpow_natCast]
    field_simp
  have hsum : ∑ c : G.Coin, 1 / 2 * Real.log (G.reach θ c) = ∑ c : G.Coin, (G.a c.1 + 1) / 2 * r c := by
    rw [Fintype.sum_sigma, Fintype.sum_sigma]
    simp only [← mul_sum, hk]
    rw [G.count' S, mul_sum]
    exact sum_congr rfl fun i _ => by ring
  have h1 : G.density θ = Real.exp (∑ c, 1 / 2 * Real.log (G.reach θ c) - ∑ c, 1 / 2 * r c) := by
    unfold Net.density
    rw [← sum_sub_distrib, Real.exp_sum]
    refine prod_congr rfl fun c _ => ?_
    rw [Real.sqrt_eq_rpow, Real.rpow_def_of_pos (div_pos (G.reach_pos hθ c) (hρ c)),
      Real.log_div (G.reach_pos hθ c).ne' (hρ c).ne']
    congr 1; ring
  have h2 : G.ref θ = Real.exp (∑ c : G.Coin, G.a c.1 / 2 * r c) := by
    unfold Net.ref
    rw [Real.exp_sum]
    refine prod_congr rfl fun c _ => ?_
    rw [Real.rpow_def_of_pos (hρ c)]; congr 1; ring
  rw [h1, h2, hsum, ← sum_sub_distrib]
  congr 1
  exact sum_congr rfl fun c _ => by ring

/-! ### The density is the square root of the determinant of the Fisher matrix -/

/-- Derivative of `log P` with respect to the coin `c` (see `Net.hasDerivAt_log_P`). -/
def Net.score (θ : G.Coin → ℝ) (c : G.Coin) (x : State n) : ℝ :=
  if G.coin x c.1 = c then (if x c.1 then 1 / θ c else -1 / (1 - θ c)) else 0

/-- `P` is affine in each coin. -/
lemma Net.P_update {θ : G.Coin → ℝ} (c : G.Coin) (h0 : θ c ≠ 0) (h1 : 1 - θ c ≠ 0) (h : ℝ) (x : State n) :
    G.P (Function.update θ c (θ c + h)) x = G.P θ x * (1 + h * G.score θ c x) := by
  classical
  unfold Net.P
  rw [← mul_prod_erase univ _ (mem_univ c.1),
    ← mul_prod_erase univ (fun k => bit (θ (G.coin x k)) (x k)) (mem_univ c.1)]
  have h2 : ∏ k ∈ univ.erase c.1, bit (Function.update θ c (θ c + h) (G.coin x k)) (x k)
      = ∏ k ∈ univ.erase c.1, bit (θ (G.coin x k)) (x k) := by
    refine prod_congr rfl fun k hk => ?_
    have : G.coin x k ≠ c := fun e => ne_of_mem_erase hk (congrArg Sigma.fst e)
    rw [Function.update_of_ne this]
  rw [h2]
  unfold Net.score
  by_cases hc : G.coin x c.1 = c
  · rw [hc, Function.update_self]
    cases hx : x c.1 <;> simp [bit] <;> field_simp; ring
  · rw [Function.update_of_ne hc]; simp [hc]

lemma Net.sum_P (θ : G.Coin → ℝ) : ∑ x, G.P θ x = 1 := by
  have h := G.sum_W ∅ (fun _ => false) θ
  simpa [Net.W, Net.P] using h

theorem Net.hasDerivAt_log_P {θ : G.Coin → ℝ} (hθ : ∀ c, θ c ∈ Set.Ioo (0:ℝ) 1) (c : G.Coin) (x : State n) :
    HasDerivAt (fun t => Real.log (G.P (Function.update θ c t) x)) (G.score θ c x) (θ c) := by
  have h0 : θ c ≠ 0 := (hθ c).1.ne'
  have h1 : 1 - θ c ≠ 0 := by linarith [(hθ c).2] |> fun h : 0 < 1 - θ c => h.ne'
  have hP : 0 < G.P θ x := prod_pos fun k _ => bit_pos (hθ _) _
  have he : (fun t => G.P (Function.update θ c t) x) = fun t => G.P θ x * (1 + (t - θ c) * G.score θ c x) := by
    funext t; rw [← G.P_update c h0 h1 (t - θ c) x]; congr 2; ring
  have hd : HasDerivAt (fun t => G.P (Function.update θ c t) x) (G.P θ x * G.score θ c x) (θ c) := by
    rw [he]
    have := ((((hasDerivAt_id (θ c)).sub_const (θ c)).mul_const (G.score θ c x)).const_add 1).const_mul (G.P θ x)
    simpa using this
  have hv : G.P (Function.update θ c (θ c)) x = G.P θ x := by rw [Function.update_eq_self]
  have := hd.log (by rw [hv]; exact hP.ne')
  rw [hv, mul_div_cancel_left₀ _ hP.ne'] at this
  exact this

/-- Fisher information matrix: mean of the product of the derivatives of the log-probability. -/
def Net.fisher (θ : G.Coin → ℝ) : Matrix G.Coin G.Coin ℝ :=
  Matrix.of fun c c' => ∑ x, G.P θ x *
    (deriv (fun t => Real.log (G.P (Function.update θ c t) x)) (θ c) *
      deriv (fun t => Real.log (G.P (Function.update θ c' t) x)) (θ c'))

theorem Net.fisher_eq_diagonal {θ : G.Coin → ℝ} (hθ : ∀ c, θ c ∈ Set.Ioo (0:ℝ) 1) :
    G.fisher θ = Matrix.diagonal fun c => G.reach θ c / (θ c * (1 - θ c)) := by
  have h0 : ∀ c, θ c ≠ 0 := fun c => (hθ c).1.ne'
  have h1 : ∀ c, 1 - θ c ≠ 0 := fun c => (by linarith [(hθ c).2] : (0:ℝ) < 1 - θ c).ne'
  have hs : ∀ c, ∑ x, G.P θ x * G.score θ c x = 0 := by
    intro c
    have h := G.sum_P (Function.update θ c (θ c + 1))
    simp only [G.P_update c (h0 c) (h1 c), mul_add, mul_one, one_mul, sum_add_distrib, G.sum_P] at h
    linarith
  ext c c'
  simp only [Net.fisher, Matrix.of_apply, (G.hasDerivAt_log_P hθ _ _).deriv]
  by_cases hc : c = c'
  · subst hc
    rw [Matrix.diagonal_apply_eq]
    have h2 : ∀ x, G.P θ x * (G.score θ c x * G.score θ c x)
        = (if G.coin x c.1 = c then G.P θ x else 0) / (θ c * (1 - θ c))
          + (1 - 2 * θ c) / (θ c * (1 - θ c)) * (G.P θ x * G.score θ c x) := by
      intro x
      have ha := h0 c
      have hb := h1 c
      unfold Net.score
      by_cases hx : G.coin x c.1 = c
      · simp only [hx, ite_true]
        cases x c.1 <;> simp <;> field_simp <;> ring
      · simp [hx]
    rw [sum_congr rfl fun x _ => h2 x, sum_add_distrib, ← mul_sum, hs, mul_zero, add_zero, ← sum_div]
    rfl
  · rw [Matrix.diagonal_apply_ne _ hc]
    have h := G.sum_P (Function.update (Function.update θ c (θ c + 1)) c' (θ c' + 1))
    have hc' : (Function.update θ c (θ c + 1)) c' = θ c' := Function.update_of_ne (Ne.symm hc) _ _
    have h2 : ∀ x, G.P (Function.update (Function.update θ c (θ c + 1)) c' (θ c' + 1)) x
        = G.P θ x * (1 + G.score θ c x) * (1 + G.score θ c' x) := by
      intro x
      have h3 := G.P_update (θ := Function.update θ c (θ c + 1)) c' (by rw [hc']; exact h0 c')
        (by rw [hc']; exact h1 c') 1 x
      rw [hc'] at h3
      rw [h3, G.P_update c (h0 c) (h1 c)]
      have h4 : G.score (Function.update θ c (θ c + 1)) c' x = G.score θ c' x := by
        unfold Net.score; rw [hc']
      rw [h4]; ring
    have h5 : ∀ x, G.P θ x * (1 + G.score θ c x) * (1 + G.score θ c' x) = G.P θ x + G.P θ x * G.score θ c x
        + G.P θ x * G.score θ c' x + G.P θ x * (G.score θ c x * G.score θ c' x) := fun x => by ring
    simp only [h2, h5, sum_add_distrib, G.sum_P, hs] at h
    linarith

/-- **The density in `Net.volume` is `√det` of the Fisher matrix.** -/
theorem Net.density_eq_sqrt_det {θ : G.Coin → ℝ} (hθ : ∀ c, θ c ∈ Set.Ioo (0:ℝ) 1) :
    G.density θ = √(G.fisher θ).det := by
  rw [G.fisher_eq_diagonal hθ, Matrix.det_diagonal]
  unfold Net.density
  refine (Real.sqrt_prod _ fun c _ => ?_).symm
  exact div_nonneg (G.reach_pos hθ c).le (mul_nonneg (hθ c).1.le (by linarith [(hθ c).2]))

theorem Net.volume_eq_integral_sqrt_det :
    G.volume = ∫ θ in Set.univ.pi (fun _ : G.Coin => Set.Ioo (0:ℝ) 1), √(G.fisher θ).det := by
  unfold Net.volume
  refine setIntegral_congr_fun (MeasurableSet.univ_pi fun _ => measurableSet_Ioo) fun θ hθ => ?_
  exact G.density_eq_sqrt_det fun c => hθ c (Set.mem_univ c)

/-- **The lower bound, stated from the Fisher matrix and Gamma functions alone.** -/
theorem Net.main :
    ∏ i, (Real.Gamma (G.a i / 2 + 1) ^ 2 / Real.Gamma (G.a i + 2)) ^ (2 ^ (G.pa i).card)
      ≤ ∫ θ in Set.univ.pi (fun _ : G.Coin => Set.Ioo (0:ℝ) 1), √(G.fisher θ).det :=
  G.Gamma_lower_le_volume.trans_eq G.volume_eq_integral_sqrt_det

/-! ### A check of the definitions: two nodes, one arrow, volume `π²` -/

def two : Net 2 where
  pa := ![∅, {0}]
  lt := by decide

example : two.volume = Real.pi ^ 2 := by
  have ht : two.Transitive := by unfold Net.Transitive; decide
  have h0 : two.a 0 = 0 := by
    unfold Net.a; rw [show (univ.filter fun k => (0 : Fin 2) ∈ two.pa k) = {1} by decide, sum_singleton,
      show (two.pa 1).card = 1 by decide, show (two.pa 0).card = 0 by decide]; norm_num
  have h1 : two.a 1 = -1 := by
    unfold Net.a; rw [show (univ.filter fun k => (1 : Fin 2) ∈ two.pa k) = ∅ by decide]; simp
  rw [two.volume_eq_lower ht, Net.lower, Fin.prod_univ_two, h0, h1,
    B_eq_Gamma (by norm_num), B_eq_Gamma (by norm_num),
    show (two.pa 1).card = 1 by decide, show (two.pa 0).card = 0 by decide]
  norm_num [Real.Gamma_one_half_eq, Real.sq_sqrt Real.pi_pos.le, Real.Gamma_two]

end Bitnet

#print axioms Bitnet.Net.lower_le_volume
#print axioms Bitnet.Net.Gamma_lower_le_volume
#print axioms Bitnet.Net.volume_eq_lower
#print axioms Bitnet.Net.main
