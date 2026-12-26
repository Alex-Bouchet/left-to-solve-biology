# An exact endpoint test for unimodality of Lea–Coulson canonical mixtures

**Supplementary mathematical note for independent review.** For the [Left to Solve problem](https://lefttosolve.com/biology/p/luria-delbruck-dsd-threshold) on the discretised Lea–Coulson canonical sequence. This is a result about positive linear combinations of canonical sequences. It makes no identification with probability mixtures of the underlying laws and no clinical claim.

[Desk #20605 by dhirabhishek](https://github.com/dhirabhishek/left-to-solve-biology/blob/8935feeb62da60a66e8abf1c44f1d8158c57de10/notes/luria-delbruck-dsd-threshold/dhirabhishek-4.md) proved unimodality for mixing on $(0,1]$ even on arbitrary increasing grids, and supplied a two-peak example beyond 1. Here I work on the **integer grid**. I give an exact test for arbitrary compact exponent intervals in $(0,\infty)$, the sharp open-at-zero cutoff, an asymptotic formula for the cutoff when the lower endpoint tends to zero, and an example with exactly three strict local maxima including the left endpoint.

The single-exponent problem has separate submissions, including [#4](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/4) and [#6](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/6). This note neither needs their proof nor claims a second settlement. See also [Pakes (2022)](https://doi.org/10.3390/axioms11110584) for the probabilistic background and desk #21026 for review of #20605.

## 1. A finite necessary and sufficient test

For $g>0$ and $x>0$, set

$$
\psi_g(x)=x\big(x^{-g}-(x+1)^{-g}\big),\qquad
D_n(g)=\psi_g(n+1)-\psi_g(n).
$$

Take $0<a<b$ and any finite nonzero positive measure $\mu$ on $[a,b]$. Put $M_n=\int\psi_g(n)\,d\mu(g)$ for $n=1,2,\ldots$. By unimodality I mean weak increase up to a maximum and weak decrease thereafter. A plateau is allowed.

**Theorem.** Every such $M$ is unimodal if and only if the following implication holds at every integer $n\ge1$.

$$
\begin{aligned}
 D_n(b)<0,\quad D_{n+1}(a)>0
 \quad\Longrightarrow\quad
 &D_n(a)>0,\\[-2pt]
 &D_n(a)D_{n+1}(b)\le D_{n+1}(a)D_n(b).
\end{aligned}
$$

Only $n$ with $n+1<1/(2a)$ need be tested. A failed test always produces a strict valley at $n+1$ using **just the two endpoints** with strictly positive weights. In particular even a search over all finite positive mixtures on the interval reduces to a finite list of two-endpoint inequalities. Rescaling weights to sum to one leaves the conclusion unchanged.

For the cutoff, write $\psi_g(x)=gx\int_0^1(x+t)^{-g-1}\,dt$. Thus

$$
 \psi'_g(x)=g\int_0^1(t-gx)(x+t)^{-g-2}\,dt.
$$

The strictly decreasing weight has weighted mean of $t$ strictly below $1/2$ by pairing $t$ with $1-t$. Hence $\psi'_g(x)<0$ if $gx\ge1/2$. This gives the finite test range and eventual strict decrease of every mixture under consideration.

### Proof of the endpoint principle

For fixed $n$, put $p=\log((n+1)/n)$, $q=\log((n+2)/(n+1))$, $r=\log((n+3)/(n+1))$. All are positive and $r>q$.

First, the function

$$
 (n+1)^gD_n(g)=2n+1-ne^{pg}-(n+1)e^{-qg}
$$

is strictly concave and vanishes at zero. Thus $D_n(g)\le0$ implies $D_n(h)<0$ for every $h>g>0$.

Second, for $w\ge0$, the scaled expression $f(g)=(n+1)^g(D_{n+1}(g)-wD_n(g))$ has the form

$$
 f(g)=A e^{pg}-B+C e^{-qg}-D e^{-rg},
$$

where $A=wn$, $B=(1+w)(n+1)+wn$, $C=n+2+(1+w)(n+1)$ and $D=n+2$. We have $f(0)=0$ and

$$
 e^{rg}f''(g)=Ap^2e^{(p+r)g}+Cq^2e^{(r-q)g}-Dr^2
$$

is strictly increasing. Therefore $f(a),f(b)\le0$ imply $f(g)\le0$ throughout $[a,b]$. Indeed if $f(x)>0$ at an interior $x$, the three secants on $[0,a],[a,x],[x,b]$ have signs nonpositive, positive, negative. By two applications of the mean value theorem $f''$ would be positive somewhere and negative later.

### From local tests to global unimodality

Write $L_n=M_{n+1}-M_n$. Once $L_m<0$, induct on $n\ge m$ with the invariant

$$
 L_n<0 \quad\text{or}\quad D_n(a)\le0.
$$

Either alternative gives $D_n(b)<0$ by strict concavity as above. In the first alternative there must be a negative increment somewhere on the support. In the second, every component increment is nonpositive. If $D_{n+1}(a)\le0$, the invariant propagates. Otherwise the test gives $D_n(a)>0$, so $L_n<0$. Put $w=D_{n+1}(a)/D_n(a)>0$. The determinant condition says $f(b)\le0$, and $f(a)=0$. Integrating the endpoint inequality gives $L_{n+1}\le wL_n<0$. This proves the invariant, which always implies $L_n\le0$. Thus a strict decline cannot be followed even after a plateau by a strict rise.

Conversely, suppose the test fails. Write $P=D_n(a)$, $Q=D_n(b)<0$, $R=D_{n+1}(a)>0$, $S=D_{n+1}(b)$. If $P\le0$, use weights $(|S|+1,R)$ at $(a,b)$. If $P>0$, let $G=PS-RQ>0$ and use

$$
 (u,v)=(-Q-\varepsilon,P),\qquad
 \varepsilon=\min\{-Q/2,G/(2R)\}.
$$

In both cases $uP+vQ<0<uR+vS$. This proves the theorem.

## 2. Sharpness at zero and a numerical boundary away from zero

On $(0,1]$ take $w=(n+1)/(n+3)$. We have $f(1)=0$ since $\psi_1(n)=1/(n+1)$. As $g\downarrow0$, $\psi_g(n)/g\to h(n)=n\log(1+1/n)$. The increments of $h$ are

$$
 d_n=\int_0^1\frac{t}{(n+t)(n+1+t)}\,dt>0.
$$

Then $d_{n+1}/d_n<w$ by comparing integrands, since $(n+t)/(n+2+t)<w$ for $0<t<1$. Hence $f(g)<0$ sufficiently near zero. The endpoint principle gives $D_{n+1}(g)\le wD_n(g)$ for every $0<g\le1$. This recovers the integer-grid case of #20605. A nonzero finite positive mixture tends to zero by dominated convergence, using $0<\psi_g(n)\le g n^{-g}$.

For **every** $b>1$, take $c>0$ large enough that $d_1+cD_1(b)<0$. Yet $d_n\sim1/(2n^2)$ and $D_n(b)=O(n^{-b-1})$ by the derivative formula, so $d_N+cD_N(b)>0$ at some finite $N$. Both strict signs persist for the mixture $\psi_g/g+c\psi_b$ for all sufficiently small $g>0$. Thus 1 is the sharp upper cutoff for intervals open at zero. The failure forces some decline followed by a rise, without specifying the distance between them.

Let $\beta(a)$ be the supremum of upper endpoints $b>a$ with the universal unimodality property on $[a,b]$, for $0<a<1$. This property is downward closed in $b$.

**Exact bracket.** For $a=1/256$,

$$
 \frac{241}{211}<\beta(1/256)<\frac{249}{218}.
$$

In this bracket the boundary is the unique zero in $b$ of
$D_6(a)D_7(b)-D_7(a)D_6(b)$. The rational replay below checks strict safety at the lower end and a strict failure only at $n=6$ at the upper end. For all other indices the test at the upper end suffices throughout the bracket. Indeed $D_n(b)<0$ for $b>1$, and whenever $D_{n+1}(a)>0$ apply the endpoint principle with $w=D_{n+1}(a)/D_n(a)$. At $n=6$ the scaled function $f$ for this $w$ already vanishes at $0,a$ and changes sign across the bracket. It has at most three distinct zeros by Rolle's theorem since $f''$ has at most one. This proves the strict bracket and identifies the limiting index.

## 3. Asymptotic location of the support boundary

**Proposition.** As $a\downarrow0$,

$$
 \beta(a)=1+\frac{4}{\sqrt3}\sqrt a+O(a).
$$

This part is an analytic argument, separate from the Lean replay.

Set $t=1/n$, $t'=t/(1+t)$ and define

$$
 F(t,g)=\int_0^1\int_0^1 [-g+t(s-gu)](1+t(u+s))^{-g-2}\,ds\,du.
$$

The derivative formula integrated from $n$ to $n+1$ gives $D_n(g)=g n^{-g-1}F(t,g)$. Write $U(t,g)=(1+t)^{-g-1}F(t',g)$. The sign of the test determinant (left minus right) for $a,b>0$ is the sign of

$$
 H(t,a,b)=\frac{F(t,a)U(t,b)-U(t,a)F(t,b)}{t}.
$$

These functions are real analytic in a neighbourhood of $(t,a,b)=(0,0,1)$, by the uniformly convergent power expansions on the integration square and removal of the zero numerator at $t=0$. In particular the following Taylor bounds are uniform there, with $\delta=b-1$,

$$
 H(t,a,1+\delta)=-a+\tfrac12\delta t-\tfrac13t^2
    +O\big(a^2+a|\delta|+at+t\delta^2+t^2|\delta|+t^3\big).
$$

Here is a coefficient check. Since $F(0,g)=-g$ and $U_t(0,g)-F_t(0,g)=g(g+1)$, the constant in $t$ is $ab(a-b)$. At $a=0$, $F(t,0)=t/2-7t^2/6+O(t^3)$ and

$$
 \frac{U(t,0)}{F(t,0)}=1-2t+\tfrac{16}{3}t^2+O(t^3).
$$

This ratio is understood by cancellation of $t$. For $b$ near 1 the other ratio is $1-(b+1)t+O(t^2)$ and at $b=1$ it is $(1+t)/(1+3t)=1-2t+6t^2+O(t^3)$. Multiplying the difference of the ratios by $F(t,0)F(t,b)/t$ yields the coefficient $b(b-1)/2$ of $t$ and the coefficient $-1/3$ of $t^2$ at $b=1$. Taylor's theorem now gives the displayed remainder.

For clarity about uniformity over the integer grid, let $z=\sqrt a$, $c=4/\sqrt3$ and take $\delta=cz\pm K z^2$, where $K$ will be fixed. For sufficiently small $z$ we have $0<\delta\le(c+1)z$, so the remainder is bounded by $C(z+t)^3$ independently of $K$. The main terms are exactly

$$
 -\tfrac13(t-\sqrt3 z)^2 \ \pm\ \tfrac12 K z^2 t.
$$

For the minus sign, outside $[\sqrt3 z/2,2\sqrt3 z]$ the negative square dominates the remainder whenever $t,z$ are sufficiently small. Inside this interval choose $K$ large enough to dominate the uniform cubic bound. Thus $H<0$ throughout the small-$t$ range. For the finitely many remaining positive integers $n$, at $(a,b)=(0,1)$ the determinant after scaling is strictly negative by $d_{n+1}/d_n<(n+1)/(n+3)$ in §2. Continuity suffices there. Since $D_n(b)<0$ and $D_{n+1}(b)<0$, a negative determinant also ensures $D_n(a)>0$ whenever $D_{n+1}(a)>0$. The minus endpoint is safe.

For the plus sign choose $n$ nearest to $1/(\sqrt3 z)$. Then $t=\sqrt3 z+O(z^2)$, the negative square is $O(z^4)$, and the positive term beats the cubic remainder for a sufficiently large fixed $K$. Both $F(t,a)$ and $U(t,a)$ are $t/2+O(z^2)>0$. This gives a failed test and proves the upper bound. Together these establish the expansion.

## 4. A mixture with exactly three strict local maxima

Consider the following positive linear combination, with the integer sequence starting at 1,

$$
 M_n=256\psi_{1/256}(n)+\frac{103}{200}\psi_{7/6}(n)+\frac{1}{100}\psi_8(n).
$$

The forward differences are negative at 1, positive at 2, negative at 3 and 4, positive from 5 through 22 and negative from 23 onwards. The three strict local maxima are **1, 3 and 23**, counting the left endpoint with its one neighbour. The two interior peaks are at 3 and 23. This is an existence example. No upper bound on the number of peaks is asserted.

The integer replay encloses all increments up to 127. For $n\ge128$ all three exponents satisfy $gn\ge1/2$, so the derivative formula proves the entire remaining tail strictly decreasing. Every absolute increment through 127 exceeds $10^{-6}$.

## 5. Reproducibility and scope of verification

The Lean file below is standalone. It uses Lean 4.33.1 with Mathlib commit `0df444a360eaa60ab8c11dca51a86af692955474`. Compile with the Mathlib environment and options `-DautoImplicit=false -DwarningAsError=true`. All seven axiom reports list only propext, Classical.choice and Quot.sound. The following declarations are the main checks.

* `endpoint` proves the extension of a common nonnegative multiplier from the two endpoints.
* `noRebound` proves that under the tests at all positive integers no later increment of any finite weighted sum is positive once an increment is negative.
* `failedTest` gives positive endpoint weights and the two strict signs for any failed test.

The written proof covers integration against a finite measure, the finite cutoff, the sharp open-at-zero result, and the boundary expansion. These extensions are outside the Lean statements. The Python replay uses standard-library integer and rational operations. It encloses $n^{-p/q}$ by consecutive multiples of $10^{-20}$, verifying both inequalities by integer powering. It certifies the numerical examples, with their infinite tails supplied analytically. Neither file needs any new data. This work was developed with OpenAI Codex (GPT-6) for Alex-Bouchet.

<details>
<summary>Endpoint.lean</summary>

```lean
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.LinearCombination

noncomputable section
namespace LeaCoulson
open Real Set

private theorem secant {f d : ℝ → ℝ} (hd : ∀ t, HasDerivAt f (d t) t)
    {l r : ℝ} (h : l < r) :
    ∃ t ∈ Ioo l r, d t = (f r - f l) / (r - l) :=
  exists_hasDerivAt_eq_slope f d h
    (fun x _ => (hd x).continuousAt.continuousWithinAt) (fun x _ => hd x)

/-- A second derivative whose positive sign persists allows no positive
island after an initial nonpositive secant from zero. -/
theorem noIsland {f d e : ℝ → ℝ} (hd : ∀ t, HasDerivAt f (d t) t)
    (he : ∀ t, HasDerivAt d (e t) t)
    (hshape : ∀ s t, s < t → 0 < e s → 0 ≤ e t)
    {a b x : ℝ} (ha : 0 < a) (hax : a ≤ x) (hxb : x ≤ b)
    (hf : f 0 = 0) (hfa : f a ≤ 0) (hfb : f b ≤ 0) :
    f x ≤ 0 := by
  by_contra! h
  have h1 : a < x := lt_of_le_of_ne hax (by rintro rfl; exact (not_lt.mpr hfa) h)
  have h2 : x < b := lt_of_le_of_ne hxb (by rintro rfl; exact (not_lt.mpr hfb) h)
  obtain ⟨p,hp,ep⟩ := secant hd ha
  obtain ⟨q,hq,eq⟩ := secant hd h1
  obtain ⟨r,hr,er⟩ := secant hd h2
  have dp : d p ≤ 0 := by
    rw [ep, hf, sub_zero, sub_zero]
    exact div_nonpos_of_nonpos_of_nonneg hfa ha.le
  have dq : 0 < d q := by
    rw [eq]
    exact div_pos (sub_pos.mpr (lt_of_le_of_lt hfa h)) (sub_pos.mpr h1)
  have dr : d r < 0 := by
    rw [er]
    exact div_neg_of_neg_of_pos (sub_neg.mpr (lt_of_le_of_lt hfb h)) (sub_pos.mpr h2)
  have pq := hp.2.trans hq.1
  have qr := hq.2.trans hr.1
  obtain ⟨s,hs,es⟩ := secant he pq
  obtain ⟨t,ht,et⟩ := secant he qr
  have pos : 0 < e s := by
    rw [es]
    exact div_pos (sub_pos.mpr (lt_of_le_of_lt dp dq)) (sub_pos.mpr pq)
  have neg : e t < 0 := by
    rw [et]
    exact div_neg_of_neg_of_pos (sub_neg.mpr (dr.trans dq)) (sub_pos.mpr qr)
  exact (not_lt.mpr (hshape s t (hs.2.trans ht.1) pos)) neg

private theorem diffExp (A p t : ℝ) :
    HasDerivAt (fun z : ℝ => A * exp (p * z)) (A * p * exp (p * t)) t := by
  have H := (((hasDerivAt_id' t).const_mul p).exp.const_mul A)
  simpa only [mul_one, mul_assoc, mul_comm, mul_left_comm] using H

theorem fourTerms {A B C D p q r a x b : ℝ}
    (hA : 0 ≤ A) (hC : 0 ≤ C) (hp : 0 < p) (hq : 0 < q) (hr : q < r)
    (ha : 0 < a) (hax : a ≤ x) (hxb : x ≤ b)
    (hz : A - B + C - D = 0)
    (hl : A * exp (p*a) - B + C * exp (-q*a) - D * exp (-r*a) ≤ 0)
    (hu : A * exp (p*b) - B + C * exp (-q*b) - D * exp (-r*b) ≤ 0) :
    A * exp (p*x) - B + C * exp (-q*x) - D * exp (-r*x) ≤ 0 := by
  let f := fun z : ℝ => A * exp (p*z) - B + C * exp (-q*z) - D * exp (-r*z)
  let d := fun z : ℝ => A*p * exp (p*z) + C*(-q) * exp (-q*z) - D*(-r) * exp (-r*z)
  let e := fun z : ℝ => A*p*p * exp (p*z) + C*(-q)*(-q) * exp (-q*z) -
    D*(-r)*(-r) * exp (-r*z)
  have hd : ∀ t, HasDerivAt f (d t) t := fun t =>
    ((((diffExp A p t).sub_const B).add (diffExp C (-q) t)).sub (diffExp D (-r) t))
  have he : ∀ t, HasDerivAt d (e t) t := fun t =>
    (((diffExp (A*p) p t).add (diffExp (C*(-q)) (-q) t)).sub (diffExp (D*(-r)) (-r) t))
  have heq (z : ℝ) : e z * exp (r*z) =
      A*p*p * exp ((p+r)*z) + C*q*q * exp ((r-q)*z) - D*r*r := by
    dsimp [e]
    rw [sub_mul, add_mul, mul_assoc (A*p*p), mul_assoc (C*(-q)*(-q)),
      mul_assoc (D*(-r)*(-r)), ← Real.exp_add, ← Real.exp_add, ← Real.exp_add,
      show -r*z+r*z = 0 by ring, Real.exp_zero, add_mul, sub_mul]
    rw [show -q*z+r*z = r*z-q*z by ring]
    ring
  have shape : ∀ s t, s < t → 0 < e s → 0 ≤ e t := by
    intro s t st pos
    have grow : e s * exp (r*s) ≤ e t * exp (r*t) := by
      rw [heq, heq]
      have rp : 0 < p+r := by linarith
      exact sub_le_sub (add_le_add
        (mul_le_mul_of_nonneg_left (Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_left st.le rp.le))
          (by positivity))
        (mul_le_mul_of_nonneg_left (Real.exp_le_exp.mpr
          (mul_le_mul_of_nonneg_left st.le (sub_nonneg.mpr hr.le))) (by positivity))) le_rfl
    exact nonneg_of_mul_nonneg_left ((mul_pos pos (Real.exp_pos _)).le.trans grow) (Real.exp_pos _)
  exact noIsland hd he shape ha hax hxb (by simpa [f] using hz) hl hu

def psi (g x : ℝ) : ℝ := x * (x ^ (-g) - (x+1) ^ (-g))
def inc (g n : ℝ) : ℝ := psi g (n+1) - psi g n

private theorem scale (n g w : ℝ) (hn : 0 < n) :
    exp (log (n+1)*g) * (inc g (n+1) - w * inc g n) =
    w*n * exp ((log (n+1)-log n)*g) - ((1+w)*(n+1)+w*n) +
    ((n+2)+(1+w)*(n+1)) * exp (-(log (n+2)-log (n+1))*g) -
    (n+2) * exp (-(log (n+3)-log (n+1))*g) := by
  have sc (x : ℝ) (hx : 0 < x) :
      exp (log (n+1)*g) * x ^ (-g) = exp ((log (n+1)-log x)*g) := by
    rw [Real.rpow_def_of_pos hx, ← Real.exp_add]
    congr 1
    ring
  have sc1 := sc (n+1) (by linarith)
  rw [sub_self, zero_mul, Real.exp_zero] at sc1
  rw [neg_sub, neg_sub, ← sc n hn, ← sc (n+2) (by linarith), ← sc (n+3) (by linarith)]
  unfold inc psi
  rw [show n+1+1 = n+2 by ring, show n+2+1 = n+3 by ring]
  linear_combination - ((1+w)*(n+1)+w*n) * sc1

/-- An endpoint certificate for adjacent increments extends throughout
the support interval of exponents. -/
theorem endpoint {n w a b g : ℝ} (hn : 0 < n) (hw : 0 ≤ w)
    (ha : 0 < a) (hag : a ≤ g) (hgb : g ≤ b)
    (hl : inc a (n+1) ≤ w * inc a n)
    (hu : inc b (n+1) ≤ w * inc b n) :
    inc g (n+1) ≤ w * inc g n := by
  have hp := sub_pos.mpr (Real.log_lt_log hn (show n < n+1 by linarith))
  have hq := sub_pos.mpr (Real.log_lt_log (show 0 < n+1 by linarith) (show n+1 < n+2 by linarith))
  have hr : log (n+2) - log (n+1) < log (n+3) - log (n+1) :=
    sub_lt_sub_right (Real.log_lt_log (by linarith : 0 < n+2) (by linarith : n+2 < n+3)) _
  have lhs := mul_nonpos_of_nonneg_of_nonpos (Real.exp_pos (log (n+1)*a)).le (sub_nonpos.mpr hl)
  have rhs := mul_nonpos_of_nonneg_of_nonpos (Real.exp_pos (log (n+1)*b)).le (sub_nonpos.mpr hu)
  rw [scale n a w hn] at lhs
  rw [scale n b w hn] at rhs
  have res := fourTerms (B := (1+w)*(n+1)+w*n) (D := n+2)
    (mul_nonneg hw hn.le) (show 0 ≤ (n+2)+(1+w)*(n+1) by positivity)
    hp hq hr ha hag hgb (by ring) lhs rhs
  rw [← scale n g w hn] at res
  exact sub_nonpos.mp (nonpos_of_mul_nonpos_right res (Real.exp_pos _))

/-- The same certificate works for every finite nonnegative mixture. -/
theorem mixture {ι : Type*} (s : Finset ι) (wt par : ι → ℝ)
    {n w a b : ℝ} (hn : 0 < n) (hw : 0 ≤ w) (ha : 0 < a)
    (hwt : ∀ i ∈ s, 0 ≤ wt i) (hs : ∀ i ∈ s, a ≤ par i ∧ par i ≤ b)
    (hl : inc a (n+1) ≤ w * inc a n)
    (hu : inc b (n+1) ≤ w * inc b n) :
    (∑ i ∈ s, wt i * inc (par i) (n+1)) ≤ w * ∑ i ∈ s, wt i * inc (par i) n := by
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i hi
  rw [mul_left_comm w]
  exact mul_le_mul_of_nonneg_left (endpoint hn hw ha (hs i hi).1 (hs i hi).2 hl hu) (hwt i hi)

/-- In the straddling case, the determinant test propagates a decline
to a strict decline for any finite nonnegative mixture. -/
theorem propagate {ι : Type*} (s : Finset ι) (wt par : ι → ℝ)
    {n a b : ℝ} (hn : 0 < n) (ha : 0 < a)
    (hwt : ∀ i ∈ s, 0 ≤ wt i) (hs : ∀ i ∈ s, a ≤ par i ∧ par i ≤ b)
    (hp : 0 < inc a n) (hr : 0 < inc a (n+1))
    (hdet : inc a n * inc b (n+1) ≤ inc a (n+1) * inc b n)
    (hdown : (∑ i ∈ s, wt i * inc (par i) n) < 0) :
    (∑ i ∈ s, wt i * inc (par i) (n+1)) < 0 := by
  let w := inc a (n+1) / inc a n
  have hw : 0 < w := div_pos hr hp
  have hl : inc a (n+1) ≤ w * inc a n := (div_mul_cancel₀ _ hp.ne').symm.le
  have hu : inc b (n+1) ≤ w * inc b n := by
    unfold w
    rw [div_mul_eq_mul_div, le_div_iff₀ hp, mul_comm (inc b (n+1))]
    exact hdet
  exact lt_of_le_of_lt (mixture s wt par hn hw.le ha hwt hs hl hu) (mul_neg_of_pos_of_neg hw hdown)

/-- If the determinant fails, two strictly positive endpoint weights
give a strict interior valley at n+1. -/
theorem strictValley {a b n : ℝ}
    (hp : 0 < inc a n) (hq : inc b n < 0) (hr : 0 < inc a (n+1))
    (hdet : inc a (n+1) * inc b n < inc a n * inc b (n+1)) :
    ∃ u v : ℝ, 0 < u ∧ 0 < v ∧
      u * inc a n + v * inc b n < 0 ∧
      0 < u * inc a (n+1) + v * inc b (n+1) := by
  let gap := inc a n * inc b (n+1) - inc a (n+1) * inc b n
  have hg : 0 < gap := sub_pos.mpr hdet
  let eps := min (-inc b n / 2) (gap / (2 * inc a (n+1)))
  have heps : 0 < eps := lt_min (by linarith) (div_pos hg (by positivity))
  have small : eps ≤ -inc b n / 2 := min_le_left _ _
  have bound : eps * (2 * inc a (n+1)) ≤ gap :=
    (le_div_iff₀ (by positivity : 0 < 2 * inc a (n+1))).mp (min_le_right _ _)
  refine ⟨-inc b n - eps, inc a n, by linarith, hp, ?_, ?_⟩
  · nlinarith only [mul_pos heps hp]
  · unfold gap at hg bound
    linarith only [hg, bound]

#print axioms endpoint
#print axioms mixture
#print axioms propagate
#print axioms strictValley


private theorem singleScale (n g : ℝ) (hn : 0 < n) :
    exp (log (n+1)*g) * inc g n =
    (2*n+1) - n * exp ((log (n+1)-log n)*g) -
      (n+1) * exp (-(log (n+2)-log (n+1))*g) := by
  have sc (x : ℝ) (hx : 0 < x) :
      exp (log (n+1)*g) * x ^ (-g) = exp ((log (n+1)-log x)*g) := by
    rw [Real.rpow_def_of_pos hx, ← Real.exp_add]
    congr 1
    ring
  have sc1 := sc (n+1) (by linarith)
  rw [sub_self, zero_mul, Real.exp_zero] at sc1
  rw [neg_sub, ← sc n hn, ← sc (n+2) (by linarith)]
  unfold inc psi
  rw [show n+1+1 = n+2 by ring]
  linear_combination (2*n+1) * sc1

/-- Beyond any nonpositive increment in the exponent variable,
the same increment is strictly negative. -/
theorem later {n a b : ℝ} (hn : 0 < n) (ha : 0 < a) (hab : a < b)
    (hz : inc a n ≤ 0) : inc b n < 0 := by
  let p := log (n+1) - log n
  let q := log (n+2) - log (n+1)
  have hp : 0 < p := sub_pos.mpr (Real.log_lt_log hn (by linarith))
  have hq : 0 < q := sub_pos.mpr (Real.log_lt_log (by linarith) (by linarith))
  let f := fun z : ℝ => n * exp (p*z) + (n+1) * exp (-q*z)
  let d := fun z : ℝ => n*p * exp (p*z) + (n+1)*(-q) * exp (-q*z)
  have hd : ∀ t, HasDerivAt f (d t) t := fun t =>
    (diffExp n p t).add (diffExp (n+1) (-q) t)
  have e (z : ℝ) : exp (log (n+1)*z) * inc z n = (2*n+1) - f z := by
    rw [singleScale n z hn]
    dsimp [f,p,q]
    ring
  have start : f 0 ≤ f a := by
    have H := mul_nonpos_of_nonneg_of_nonpos (exp_pos (log (n+1)*a)).le hz
    rw [e] at H
    have h0 : f 0 = 2*n+1 := by simp [f]; ring
    rw [h0]
    linarith
  obtain ⟨s,hs,es⟩ := secant hd ha
  obtain ⟨t,ht,et⟩ := secant hd hab
  have st := hs.2.trans ht.1
  have ds : 0 ≤ d s := by
    rw [es]
    exact div_nonneg (sub_nonneg.mpr start) (by linarith)
  have dt : d s < d t := by
    apply add_lt_add
    · exact mul_lt_mul_of_pos_left (exp_lt_exp.mpr (mul_lt_mul_of_pos_left st hp)) (by positivity)
    · exact mul_lt_mul_of_neg_left (exp_lt_exp.mpr
        (mul_lt_mul_of_neg_left st (neg_neg_of_pos hq)))
        (mul_neg_of_pos_of_neg (by linarith) (neg_neg_of_pos hq))
  have hdiff := lt_of_le_of_lt ds dt
  rw [et] at hdiff
  have hpos := (div_pos_iff_of_pos_right (sub_pos.mpr hab)).mp hdiff
  have habove : 2*n+1 ≤ f a := by simpa [f, show n + (n+1) = 2*n+1 by ring] using start
  have H := sub_neg.mpr (lt_of_le_of_lt habove (sub_pos.mp hpos))
  rw [← e] at H
  exact neg_of_mul_neg_right H (exp_pos _).le

def avg {ι : Type*} (s : Finset ι) (wt par : ι → ℝ) (n : ℝ) : ℝ :=
  ∑ i ∈ s, wt i * inc (par i) n

def test (a b n : ℝ) : Prop :=
  inc b n < 0 → 0 < inc a (n+1) →
  0 < inc a n ∧ inc a n * inc b (n+1) ≤ inc a (n+1) * inc b n

private theorem allDown {ι : Type*} (s : Finset ι) (wt par : ι → ℝ)
    {n a : ℝ} (hn : 0 < n) (ha : 0 < a) (hwt : ∀ i ∈ s, 0 ≤ wt i)
    (hs : ∀ i ∈ s, a ≤ par i) (hx : inc a n ≤ 0) : avg s wt par n ≤ 0 := by
  apply Finset.sum_nonpos
  intro i hi
  apply mul_nonpos_of_nonneg_of_nonpos (hwt i hi)
  rcases (hs i hi).eq_or_lt with h|h
  · rw [← h]
    exact hx
  · exact (later hn ha h hx).le

private theorem endDown {ι : Type*} (s : Finset ι) (wt par : ι → ℝ)
    {n a b : ℝ} (hn : 0 < n) (ha : 0 < a) (hab : a < b)
    (hwt : ∀ i ∈ s, 0 ≤ wt i) (hs : ∀ i ∈ s, a ≤ par i ∧ par i ≤ b)
    (h : avg s wt par n < 0 ∨ inc a n ≤ 0) : inc b n < 0 := by
  rcases h with h | h
  · by_contra! hnb
    apply (not_lt.mpr _ ) h
    apply Finset.sum_nonneg
    intro i hi
    apply mul_nonneg (hwt i hi)
    rcases (hs i hi).2.eq_or_lt with e|e
    · rw [e]
      exact hnb
    · by_contra! hneg
      exact (not_lt.mpr hnb) (later hn (ha.trans_le (hs i hi).1) e hneg.le)
  · exact later hn ha hab h

/-- If the endpoint tests hold, no strict fall is ever followed by
a strict rise, including after any number of zero increments. -/
theorem noRebound {ι : Type*} (s : Finset ι) (wt par : ι → ℝ)
    {a b : ℝ} (ha : 0 < a) (hab : a < b)
    (hwt : ∀ i ∈ s, 0 ≤ wt i) (hs : ∀ i ∈ s, a ≤ par i ∧ par i ≤ b)
    (ht : ∀ n : ℕ, 0 < n → test a b n)
    {m k : ℕ} (hm : 0 < m) (hmk : m ≤ k) (hfall : avg s wt par m < 0) :
    avg s wt par k ≤ 0 := by
  have inv : avg s wt par k < 0 ∨ inc a k ≤ 0 := by
    induction k, hmk using Nat.le_induction with
    | base => exact Or.inl hfall
    | succ k hmk ih =>
      rw [Nat.cast_succ]
      have hk := hm.trans_le hmk
      have hk' : (0 : ℝ) < k := by exact_mod_cast hk
      have hb := endDown s wt par hk' ha hab hwt hs ih
      rcases le_or_gt (inc a (k+1)) 0 with hz|hz
      · exact Or.inr hz
      obtain ⟨hp,hd⟩ := ht k hk hb hz
      exact Or.inl (propagate s wt par hk' ha hwt hs hp hz hd (ih.resolve_right (not_le.mpr hp)))
  exact inv.elim (fun h => h.le)
    (allDown s wt par (by exact_mod_cast hm.trans_le hmk) ha hwt (fun i hi => (hs i hi).1))

#print axioms later
#print axioms noRebound


/-- Failure of a single test gives a strict valley using just the
two endpoints, even if the left endpoint increment was nonpositive. -/
theorem failedTest {a b n : ℝ} (h : ¬test a b n) :
    ∃ u v : ℝ, 0 < u ∧ 0 < v ∧
      u * inc a n + v * inc b n < 0 ∧
      0 < u * inc a (n+1) + v * inc b (n+1) := by
  unfold test at h
  push Not at h
  obtain ⟨hb,hr,hf⟩ := h
  rcases le_or_gt (inc a n) 0 with hp|hp
  · let den := |inc b (n+1)| + 1
    have dpos : 0 < den := by unfold den; positivity
    refine ⟨den, inc a (n+1), dpos, hr, ?_, ?_⟩
    · exact add_neg_of_nonpos_of_neg (mul_nonpos_of_nonneg_of_nonpos dpos.le hp)
        (mul_neg_of_pos_of_neg hr hb)
    · rw [mul_comm den, ← mul_add]
      exact mul_pos hr (by unfold den; linarith [neg_le_abs (inc b (n+1))])
  · exact strictValley hp hb hr (hf hp)

#print axioms failedTest

end LeaCoulson
```

</details>

<details>
<summary>ThreePeaks.py</summary>

```python
"""Exact rational boxes for the three-mode example. Standard Python 3."""
from fractions import Fraction as Q
from functools import lru_cache

S = 10**20
weights = [(Q(256), 1, 256), (Q(103, 200), 7, 6), (Q(1, 100), 8, 1)]

@lru_cache(None)
def power(n, p, q):
    # floor(S * n**(-p/q)) by an integer binary search
    target = S**q // n**p
    lo, hi = 0, S + 1
    while hi - lo > 1:
        m = (lo + hi) // 2
        if m**q <= target:
            lo = m
        else:
            hi = m
    assert lo**q * n**p <= S**q < hi**q * n**p
    return Q(lo, S), Q(hi, S)

def level(n):
    lo = hi = Q(0)
    for w, p, q in weights:
        a, b = power(n, p, q)
        c, d = power(n+1, p, q)
        lo += w*n*(a-d)
        hi += w*n*(b-c)
    return lo, hi

signs = []
margins = []
for n in range(1, 128):
    a, b = level(n)
    c, d = level(n+1)
    assert c > b or d < a
    signs.append('+' if c > b else '-')
    margins.append(max(c-b, a-d))
print('Runs start at', [(i+1, s) for i, s in enumerate(signs)
                          if not i or signs[i-1] != s])
print('Minimum certified absolute increment', min(margins))
assert ''.join(signs) == '-+--' + '+'*18 + '-'*105
# n >= 128 uses the integral argument in the note.

def delta(n, exponent):
    p, q = exponent
    a, b = power(n, p, q)
    c, d = power(n+1, p, q)
    e, f = power(n+2, p, q)
    return ((2*n+1)*c - n*b - (n+1)*f,
            (2*n+1)*d - n*a - (n+1)*e)

def product_box(u, v):
    vals = [x*y for x in u for y in v]
    return min(vals), max(vals)

def sign(box):
    l, h = box
    assert l <= h
    assert l > 0 or h < 0
    return 1 if l > 0 else -1

def failures(a, b):
    fail = []
    for n in range(1, 128):
        p, q = delta(n, a), delta(n, b)
        r, s = delta(n+1, a), delta(n+1, b)
        if sign(q) < 0 and sign(r) > 0:
            assert sign(p) > 0
            x, y = product_box(p, s), product_box(r, q)
            det = (x[0]-y[1], x[1]-y[0])
            if sign(det) > 0:
                fail.append(n)
    return fail

for b, expected in [((241,211), []), ((249,218), [6])]:
    got = failures((1,256), b)
    print('Right endpoint', Q(*b), 'failed indices', got)
    assert got == expected
```

Expected output

```text
Runs start at [(1, '-'), (2, '+'), (3, '-'), (5, '+'), (23, '-')]
Minimum certified absolute increment 12044150792731447/10000000000000000000000
Right endpoint 241/211 failed indices []
Right endpoint 249/218 failed indices [6]
```

</details>
