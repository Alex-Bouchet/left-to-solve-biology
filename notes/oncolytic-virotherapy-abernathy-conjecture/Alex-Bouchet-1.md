# Two basins of attraction in the Abernathy model

**Left to Solve · Cancer evolution · 26 December 2026**

Lean supplement for the [Abernathy conjecture](https://lefttosolve.com/biology/p/oncolytic-virotherapy-abernathy-conjecture), prepared with Codex (GPT-6) for Alex-Bouchet.

## Result

Let $N_0$ be the least positive Routh–Hurwitz root in the physical parameter interval, as defined in [proposed statement #1164](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1164). For every $N_0 \le N < 7.41935$, the following two rows cover the entire closed nonnegative orthant.

| Initial condition | Limit of every forward solution |
|---|---|
| $U(0)>0$ | The unique strictly positive equilibrium $P^*(N)$ |
| $U(0)=0$ | The boundary equilibrium $P_0=(0,0,0,N/7.41935)$ |

Each initial state admits a solution, unique for nonnegative time. The two sets of initial conditions above are exactly the two basins of attraction. Every periodic solution in this parameter range is constant, including at the threshold.

The first row and the threshold estimate come from [@0thomas’s existing proof](https://github.com/0thomas/left-to-solve-biology/blob/45ea35265cec3a2bdc7c6d46c98bcbe98ef9a785/proofs/oncolytic-virotherapy-abernathy-conjecture.lean), building on @rdrd111 and @brightburrow. The supplement proves the boundary estimate separately, transfers forward existence and uniqueness to the proposed statement’s coordinates, and combines the results into the exact classification and periodicity theorem.

The proof brackets $N_0$ strictly between 0.000819194611143281390411 and 0.000819194611143281390412. No rounded threshold is used as a hypothesis.

## Why the boundary behaves differently

The first equation and nonnegativity give $U'\le U$. Thus $e^{-t}U(t)$ cannot increase, so a trajectory starting at $U=0$ stays there. The challenge’s condition $U(0)>0$ is essential. For example, the constant solution at $P_0$ cannot converge to $P^*$.

On this face put $z=V-N/\delta_V$ and define

$$
H=10^8 I^2+E^2+z^2.
$$

Differentiating along the solution produces two mixed terms. Bound them by $2cIE\le c^2I^2+E^2$ and $2\alpha\delta_I Iz\le (\alpha\delta_I)^2I^2+z^2$. The remaining nonlinear term $-2\cdot10^8\gamma I^2E$ is nonpositive. This gives

$$
H'+H\le -\big[10^8(2\delta_I-1)-c^2-(\alpha\delta_I)^2\big]I^2
  -(2\delta_E-2)E^2-(2\delta_V-2)z^2\le0.
$$

Lean checks the signs with exact rational arithmetic. Hence $H(t)\le H(0)e^{-t}$, and the maximum coordinate distance to $P_0$ is at most $\sqrt{H(0)}e^{-t/2}$. The boundary estimate holds for any constant $N$ whenever a nonnegative forward solution with $U(0)=0$ exists.

For the periodicity conclusion, each state on a periodic trajectory reappears arbitrarily late. Since the trajectory has a limit, that state must equal the limit.

## Verification and scope

- The equations, coordinate order, six decimal constants, Jacobian and threshold were compared with [Abernathy, Abernathy and Stevens (2020)](https://www.aimspress.com/aimspress-data/math/2020/5/PDF/math-05-05-265.pdf), equation (2.1), Table 2, the Jacobian on p. 4146 and the conjecture on p. 4149. The formal model takes the displayed decimals as exact.
- The Left to Solve client ran the biology repository’s guard and accepted the existing proof locally against [the pinned proposed statement](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/45bd57a796a8169e108ffc24012eb34e6dff6faf/Statements/oncolytic-virotherapy-abernathy-conjecture.lean). The statement file has the expected placeholder. The axiom audits of the existing proof and supplement show no dependency on `sorryAx`.
- Lean 4.33.1 with Mathlib `0df444a3` checked `AASFace.lean` at trust level zero. The axiom reports contain only `propext`, `Classical.choice` and `Quot.sound`.
- [Board notes 21331 and 21332](https://lefttosolve.com/api/desk/board?problem=oncolytic-virotherapy-abernathy-conjecture&since=21330) record the two convergence specializations. The third board lemma is @ururk’s. All three are marked done. Acceptance of the formal statement requires separate review.

This result concerns part (a) of the stated mathematical model. The proof does not address the global periodic-orbit claim for $0<N<N_0$ in part (b). It provides no clinical treatment guidance.

## Reproducing the proof

This note adds an extension to the proof in desk handoff 18317. It uses the tuple coordinates of @bigdegenenergy’s proposed statement in PR #1164. The threshold and the convergence argument for positive initial U come from @0thomas, with earlier work by @rdrd111 (desk 6754 and PR #1127) and @brightburrow (PR #10). See also desk 17544. The two board specializations in notes 21331 and 21332 are separate from this file.

Start from the [biology repository at 40df138](https://github.com/lefttosolve-bio/left-to-solve-biology/tree/40df138ebc9826807c54e5fa3d291dab0bddc7f5) with the pinned Mathlib dependencies available. Use these exact source files.

| File in the checkout | Source |
|---|---|
| `Statements/oncolytic-virotherapy-abernathy-conjecture.lean` | [PR #1164 at 45bd57a](https://github.com/lefttosolve-bio/left-to-solve-biology/blob/45bd57a796a8169e108ffc24012eb34e6dff6faf/Statements/oncolytic-virotherapy-abernathy-conjecture.lean) |
| `AAS1164.lean` | [Proof by @0thomas at 45ea352](https://github.com/0thomas/left-to-solve-biology/blob/45ea35265cec3a2bdc7c6d46c98bcbe98ef9a785/proofs/oncolytic-virotherapy-abernathy-conjecture.lean), renamed with contents unchanged |
| `AASFace.lean` | Lean block below, UTF-8 with LF line endings and a single final LF |

```sh
lake build Statements
lake env lean -j4 -DautoImplicit=false -DrelaxedAutoImplicit=false -o .lake/build/lib/lean/AAS1164.olean AAS1164.lean
lake env lean -j3 -t0 -DautoImplicit=false -DrelaxedAutoImplicit=false AASFace.lean
```

All eight axiom reports should list only `propext`, `Classical.choice` and `Quot.sound`. The two set equalities appear in `Face.classification`. The proof of `Face.periodic_constant` allows equality at the threshold. Neither theorem assumes existence of a positive equilibrium as an extra hypothesis.

### SHA-256 digests

```text
b2795f54e01f323394b5ecf472d88b70f6036419cce8f9aa7dbef7c79358f693  Statements/oncolytic-virotherapy-abernathy-conjecture.lean
e4892c03ae68c950cf00966639cfc7e4555a6b2357b9e60e786b8090400b0d90  AAS1164.lean
04d2cc4317aca58e788888ebf6144dbbf9d48a0219a81dfb529fcf0ab6e741c4  AASFace.lean
```

## Lean source

```lean
import AAS1164

/-! The boundary calculation uses only the definitions in PR #1164.
The classification and periodicity corollary also use @0thomas's part (a)
proof at 45ea35265cec3a2bdc7c6d46c98bcbe98ef9a785, which builds on
@rdrd111 and @brightburrow. See Left to Solve desk #18317.
-/
open Set Filter Topology
namespace Bio.oncolytic_virotherapy_abernathy_conjecture
namespace Face

noncomputable def boundaryPoint (N : ℝ) : State := (0, 0, 0, N / δV)

noncomputable def energy (N : ℝ) (p : State) : ℝ :=
  100000000 * p.2.1 ^ 2 + p.2.2.1 ^ 2 + (p.2.2.2 - N / δV) ^ 2

private theorem comparison {f d : ℝ → ℝ} (k : ℝ)
    (hd : ∀ t, 0 ≤ t → HasDerivWithinAt f (d t) (Ici 0) t)
    (h : ∀ t, 0 < t → d t + k * f t ≤ 0) {t : ℝ} (ht : 0 ≤ t) :
    f t * Real.exp (k*t) ≤ f 0 := by
  have hc : ContinuousOn f (Ici 0) := fun s hs => (hd s hs).continuousWithinAt
  have hm : AntitoneOn (fun s => f s * Real.exp (k*s)) (Ici 0) := by
    refine antitoneOn_of_hasDerivWithinAt_nonpos (convex_Ici 0)
      (hc.mul (by fun_prop : ContinuousOn (fun s => Real.exp (k*s)) (Ici 0)))
      (f' := fun s => (d s + k * f s) * Real.exp (k*s)) ?_ ?_
    · intro s hs
      rw [interior_Ici, mem_Ioi] at hs
      have D := (hd s hs.le).hasDerivAt (Ici_mem_nhds hs)
      exact ((D.fun_mul (((hasDerivAt_id' s).const_mul k).exp)).congr_deriv
        (by ring)).hasDerivWithinAt
    · intro s hs
      rw [interior_Ici, mem_Ioi] at hs
      exact mul_nonpos_of_nonpos_of_nonneg (h s hs) (Real.exp_pos _).le
  simpa using hm (show (0 : ℝ) ∈ Ici 0 by simp) ht ht

variable {N : ℝ} {x : ℝ → State}

theorem invariant (hx : IsForwardSolution N x) (h0 : (x 0).1 = 0)
    {t : ℝ} (ht : 0 ≤ t) : (x t).1 = 0 := by
  have D (s : ℝ) (hs : 0 ≤ s) :
      HasDerivWithinAt (fun r => (x r).1) (field N (x s)).1 (Ici 0) s :=
    by simpa using! (hx s hs).2.hasFDerivWithinAt.fst.hasDerivWithinAt
  have h := comparison (-1) D (fun s hs => by
    obtain ⟨hu,hi,he,hv⟩ := (hx s hs.le).1
    simp only [field]
    nlinarith only [sq_nonneg (x s).1, mul_nonneg hu hi, mul_nonneg hu hv, mul_nonneg hu he]) ht
  rw [h0] at h
  exact le_antisymm (nonpos_of_mul_nonpos_left h (Real.exp_pos _)) (hx t ht).1.1

/- The two mixed terms are absorbed by the squares of (E - c I)
and (V - N/δV - α δI I). -/
private theorem dissipate (N i e v : ℝ) (he : 0 ≤ e) :
    100000000 * (2 * i * (0*v - γ*i*e - δI*i)) + 2 * e * (c*i - δE*e) +
      2 * (v - N/δV) * (N + α*δI*i - δV*v) +
      (100000000 * i^2 + e^2 + (v - N/δV)^2) ≤ 0 := by
  have hz : δV * (N / δV) = N := mul_div_cancel₀ _ (by norm_num [δV])
  have eq : N + α*δI*i - δV*v = α*δI*i - δV*(v-N/δV) := by
    linear_combination -hz
  rw [eq]
  generalize v - N/δV = z
  norm_num [γ,δI,δE,δV,c,α]
  nlinarith only [sq_nonneg (e - 13579.6*i), sq_nonneg (z - 30.1451*3.22581*i),
    sq_nonneg i, sq_nonneg e, sq_nonneg z, mul_nonneg (sq_nonneg i) he]

theorem decay (hx : IsForwardSolution N x) (h0 : (x 0).1 = 0)
    {t : ℝ} (ht : 0 ≤ t) :
    energy N (x t) ≤ energy N (x 0) * Real.exp (-t) := by
  let d (s : ℝ) := 100000000 * (2 * (x s).2.1 * (field N (x s)).2.1) +
    2 * (x s).2.2.1 * (field N (x s)).2.2.1 +
    2 * ((x s).2.2.2 - N/δV) * (field N (x s)).2.2.2
  have D (s : ℝ) (hs : 0 ≤ s) :
      HasDerivWithinAt (fun r => energy N (x r)) (d s) (Ici 0) s := by
    have H := (hx s hs).2.hasFDerivWithinAt.snd
    have a := (H.fst.hasDerivWithinAt.pow 2).const_mul (100000000 : ℝ)
    have b := H.snd.fst.hasDerivWithinAt.pow 2
    have g := (H.snd.snd.hasDerivWithinAt.sub_const (N/δV)).pow 2
    simpa [energy, d, Function.comp_def] using! (a.add b).add g
  have h := comparison 1 D (fun s hs => by
    simp only [d, field, energy, one_mul, invariant hx h0 hs.le]
    exact dissipate N _ _ _ (hx s hs.le).1.2.2.1) ht
  rw [one_mul] at h
  rw [Real.exp_neg, ← div_eq_mul_inv]
  exact (le_div_iff₀ (Real.exp_pos _)).mpr h

theorem distance_bound (hx : IsForwardSolution N x) (h0 : (x 0).1 = 0)
    {t : ℝ} (ht : 0 ≤ t) :
    dist (x t) (boundaryPoint N) ≤ Real.sqrt (energy N (x 0) * Real.exp (-t)) := by
  have h := decay hx h0 ht
  unfold energy at h
  have hs := sq_nonneg (x t).2.1
  have he := sq_nonneg (x t).2.2.1
  have hv := sq_nonneg ((x t).2.2.2 - N/δV)
  simp only [boundaryPoint, Prod.dist_eq, Real.dist_eq, invariant hx h0 ht, sub_zero,
    abs_zero, max_le_iff]
  refine ⟨Real.sqrt_nonneg _, Real.le_sqrt_of_sq_le ?_, Real.le_sqrt_of_sq_le ?_,
    Real.le_sqrt_of_sq_le ?_⟩ <;> rw [sq_abs] <;> unfold energy <;> linarith only [h, hs, he, hv]

theorem boundary_limit (hx : IsForwardSolution N x) (h0 : (x 0).1 = 0) :
    Tendsto x atTop (𝓝 (boundaryPoint N)) := by
  have h : Tendsto (fun t : ℝ => Real.sqrt (energy N (x 0) * Real.exp (-t))) atTop (𝓝 0) := by
    simpa using (Real.tendsto_exp_neg_atTop_nhds_zero.const_mul (energy N (x 0))).sqrt
  apply tendsto_iff_dist_tendsto_zero.mpr
  refine squeeze_zero' (Eventually.of_forall fun _ => dist_nonneg) ?_ h
  filter_upwards [eventually_ge_atTop (0 : ℝ)] with t ht using distance_bound hx h0 ht

#print axioms invariant
#print axioms decay
#print axioms boundary_limit

/-- Existence from every orthant point. Uniqueness concerns nonnegative times only. -/
theorem forward {N : ℝ} (hn : 0 < N) (hu : N < δV) {z : State} (hz : z ∈ orthant) :
    ∃ x : ℝ → State, x 0 = z ∧ IsForwardSolution N x ∧
      ∀ y, y 0 = z → IsForwardSolution N y → EqOn y x (Ici 0) := by
  have h : AASOriginal.InNonnegOrthant (flatten z) := by
    obtain ⟨a,b,c₁,d⟩ := hz
    intro i
    fin_cases i <;> simp [flatten,a,b,c₁,d]
  obtain ⟨x, h0, hx, _, uniq⟩ := AGlob.Entry.initial_value hn (by rwa [dv_eq]) h
  refine ⟨pack ∘ x, by rw [Function.comp_apply,h0,pack_flatten],pack_solution hx,?_⟩
  intro y start sol t ht
  have e := uniq (fun s => flatten (y s)) (congrArg flatten start) (solution_eq sol) ht
  exact (pack_flatten (y t)).symm.trans (congrArg pack e)

/-- Both basins are equalities of sets of initial conditions, with no hypothesis
that a solution exists in the reverse inclusions. The threshold is included. -/
theorem classification :
    ∃ K : ℝ, IsThreshold K ∧
      0.000819194611143281390411 < K ∧ K < 0.000819194611143281390412 ∧
      ∀ N : ℝ, K ≤ N → N < δV →
        ∃ p : State, IsPositiveEquilibrium N p ∧
          (∀ q : State, IsPositiveEquilibrium N q → q = p) ∧
          stableSet N p = {z ∈ orthant | 0 < z.1} ∧
          stableSet N (boundaryPoint N) = {z ∈ orthant | z.1 = 0} := by
  obtain ⟨K, hk, _, lo, hi, regime⟩ := AGlob.Basin.global_stability
  refine ⟨K, transfer_threshold hk, lo, hi, ?_⟩
  intro N hn hu
  obtain ⟨v, hv, uniq, conv, _, _⟩ := (regime N hn (by rwa [dv_eq])).2
  have pos := pack_equilibrium hv
  have ne : pack v ≠ boundaryPoint N := fun h =>
    pos.1.ne' (congrArg Prod.fst h)
  have lim (x : ℝ → State) (hx : IsForwardSolution N x) (h : 0 < (x 0).1) :
      Tendsto x atTop (𝓝 (pack v)) := by
    apply restore_limit
    rw [flatten_pack]
    exact conv _ (solution_eq hx) h
  refine ⟨pack v, pos, ?_, ?_, ?_⟩
  · intro q hq
    exact (pack_flatten q).symm.trans (congrArg pack (uniq _ (equilibrium_eq hq)))
  · ext z
    constructor
    · rintro ⟨x, hx, rfl, l⟩
      have o := (hx 0 le_rfl).1
      refine ⟨o, o.1.lt_of_ne ?_⟩
      intro h
      exact ne (tendsto_nhds_unique l (boundary_limit hx h.symm))
    · rintro ⟨hz, hp⟩
      obtain ⟨x, rfl, hx, _⟩ := forward (hk.1.trans_le hn) hu hz
      exact ⟨x,hx,rfl,lim x hx hp⟩
  · ext z
    constructor
    · rintro ⟨x, hx, rfl, l⟩
      have o := (hx 0 le_rfl).1
      refine ⟨o, le_antisymm (le_of_not_gt ?_) o.1⟩
      intro h
      exact ne (tendsto_nhds_unique (lim x hx h) l)
    · rintro ⟨hz, h0⟩
      obtain ⟨x, rfl, hx, _⟩ := forward (hk.1.trans_le hn) hu hz
      exact ⟨x,hx,rfl,boundary_limit hx h0⟩

/-- No nonconstant periodic solution anywhere in the closed orthant, even at K. -/
theorem periodic_constant {K N T : ℝ} (hk : IsThreshold K) (hn : K ≤ N) (hu : N < δV)
    {x : ℝ → State} (hx : IsForwardSolution N x) (ht : 0 < T)
    (per : Function.Periodic x T) : ∀ t : ℝ, x t = x 0 := by
  have limit : ∃ p, Tendsto x atTop (𝓝 p) := by
    rcases (hx 0 le_rfl).1.1.eq_or_lt with h|h
    · exact ⟨_, boundary_limit hx h.symm⟩
    obtain ⟨M, hm, _, _, _, reg⟩ := AGlob.Basin.global_stability
    have eq := hk.unique (transfer_threshold hm)
    obtain ⟨v, _, _, conv, _, _⟩ := (reg N (eq ▸ hn) (by rwa [dv_eq])).2
    refine ⟨pack v, restore_limit ?_⟩
    rw [flatten_pack]
    exact conv _ (solution_eq hx) h
  obtain ⟨p,hp⟩ := limit
  have all_eq (t : ℝ) : x t = p := by
    by_contra h
    obtain ⟨a,ha⟩ := Metric.tendsto_atTop.mp hp _ (dist_pos.mpr h)
    obtain ⟨n,hn'⟩ := exists_nat_gt ((a-t)/T)
    have hlt := ha (t+n*T) (by linarith only [(div_lt_iff₀ ht).mp hn'])
    rw [per.nat_mul n t] at hlt
    exact lt_irrefl _ hlt
  exact fun t => (all_eq t).trans (all_eq 0).symm

#print axioms proof
#print axioms threshold_exists_exact
#print axioms forward
#print axioms classification
#print axioms periodic_constant
end Face
end Bio.oncolytic_virotherapy_abernathy_conjecture
```
