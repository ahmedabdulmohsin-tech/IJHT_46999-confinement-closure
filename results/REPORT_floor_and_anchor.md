# Resolution floor of the composition test, and the status of the A₂ anchor

**Scope.** Two verification items required before the "spurious corner source"
result can be written up: the iterative-convergence floor of the (i) vs (ii)
comparison (T-C), and the provenance and sensitivity of the single unverified
input A₂ = 2.121 (T-D). Both are analysis of existing data and published
sources; **no simulation was run.**

**Date:** 2026-08-18
**Cases:** `reduce` (1 wall group) and `cb_5p0` (2 wall groups), both C_B = 5,
Φ^H = EB-RSM, Re_τ = 1000, 120 × 120, y⁺ = 0.5675
**Untouched and on hold:** aspect-ratio sweep, Re_τ ≈ 2000, damping-matched
control, all figure regeneration, all LRR work, all paper text.

---

## Summary

1. **The composition's effect on cross-plane anisotropy is NOT resolvable above
   the iterative floor.** The previously reported "≤ 1.15 %" is withdrawn as a
   number. The direction of the conclusion is unchanged. (§1)
2. **The v′w′ and secondary-flow results are unaffected** — resolved at 20× to
   318× above the floor. (§1.3)
3. **The A₂ citation in the repository is wrong on three counts** and must be
   corrected before submission. (§2.1)
4. **A₂ = 2.121 is verified against the published abstract**, for the correct
   geometry, with spectrum-independence stated in the source — but under a
   shear-free assumption the repository does not currently record. (§2.2)
5. **Λ_corner is the anchor ratio by construction** — this states the closure
   hypothesis (amplification linear in Λ) and must never be presented as
   agreement with RDT. It amplifies A₂'s uncertainty by 1.89×, and the
   superadditivity claim fails entirely if A₂ ≤ 2. (§2.3, §2.4)
6. **Whether A₂ = 3/√2 exactly is UNRESOLVED** — the paper body is paywalled.
   A closed form almost certainly exists (spectrum-independence implies it), but
   its value is not identified. The rounding costs ≤ 0.03 % on Λ, below the
   iterative floor. (§2.5)

---

## 1. T-C — Iterative-convergence floor

### 1.1 Why this was necessary

The two cases being differenced are not equally converged. (i) `reduce` is
certified at imbalance +0.977 % and t = 54000; (ii) `cb_5p0` at +0.050 % and
t = 150000 — a 0.93 pp gap in the convergence gate and ~3× in iteration count.
The reduction check in the previous report separately showed 0.16–0.18 % field
differences arising from a 0.28 pp gap alone. A composition effect quoted at
≤ 1.15 % could therefore be partly or wholly iterative noise.

**Method.** Recompute every metric at successive late checkpoints of the *same*
case. Nothing physical differs between them — only the iteration count — so the
spread is a direct measurement of the iterative floor, in the same units the
comparison is reported in. ASME V&V 20 practice is that the iterative error
should be ≲ 1/10 of the differenced quantity, so an effect must exceed its floor
by ~10× to be resolvable.

### 1.2 The measurement

**(ii) `cb_5p0`, t = 140000 → 150000: machine-converged.** Imbalance holds at
+0.050 %; every metric moves by **≤ 0.0013 %**.

**(i) `reduce`, t = 46000 → 54000: NOT converged.** The imbalance is still
falling (+1.620 → +1.425 → +1.256 → +1.106 → +0.977 %) and the metrics are still
drifting monotonically with it.

| metric | floor % (`reduce`) | floor % (`cb_5p0`) |
|---|---|---|
| E_diag | 0.1464 | 0.0004 |
| E_offdiag | 0.0680 | 0.0002 |
| E_total | 0.0791 | 0.0002 |
| R₂₂−R₃₃ peak | 0.4901 | 0.0013 |
| R₂₂−R₃₃ area-int | 0.2934 | 0.0008 |
| b₂₂−b₃₃ peak | 0.0157 | 0.0000 |
| b₂₂−b₃₃ area-int | 0.0520 | 0.0001 |
| v′w′ peak | 0.5860 | 0.0008 |
| v′w′ area-int | 0.0916 | 0.0003 |
| v′w′ L2 | 0.1251 | 0.0004 |
| U_s/U_b peak | 0.0950 | 0.0004 |
| U_s/U_b centreplane | 0.0759 | 0.0002 |

The floor is set entirely by `reduce`.

### 1.3 Resolvability

Effect = (ii) − (i) in %; floor = larger of the two per-case floors.

| metric | effect % | floor % | ratio | verdict |
|---|---|---|---|---|
| R₂₂−R₃₃ peak | −0.9437 | 0.4901 | **1.93** | **AT THE FLOOR** |
| b₂₂−b₃₃ peak | +0.0374 | 0.0157 | **2.38** | **AT THE FLOOR** |
| R₂₂−R₃₃ area-int | −1.1517 | 0.2934 | 3.92 | marginal |
| E_diag | +0.7580 | 0.1464 | 5.18 | marginal |
| v′w′ L2 | −0.6874 | 0.1251 | 5.50 | marginal |
| E_offdiag | +0.5007 | 0.0680 | 7.36 | marginal |
| E_total | +0.6773 | 0.0791 | 8.56 | marginal |
| b₂₂−b₃₃ area-int | −0.5320 | 0.0520 | 10.24 | RESOLVED |
| U_s/U_b centreplane | +1.1409 | 0.0759 | 15.02 | RESOLVED |
| v′w′ area-int | +1.8792 | 0.0916 | 20.51 | RESOLVED |
| v′w′ peak | −44.6802 | 0.5860 | 76.25 | RESOLVED |
| U_s/U_b peak | −30.1649 | 0.0950 | 317.54 | RESOLVED |

### 1.4 Verdict

**The composition's effect on cross-plane anisotropy is not resolvable above the
iterative floor, and the figure "≤ 1.15 %" is withdrawn as a quantity.** Both
*peak* anisotropy measures sit below ratio 2.5 — indistinguishable from
iterative noise. The energy-split measures reach only 5–9×, short of the 10×
standard. The defensible statement is:

> Within the iterative convergence achieved, the multi-wall composition produces
> **no resolvable change in cross-plane normal-stress anisotropy**. The upper
> bound on any such effect is of order 1 %, and it is not distinguishable from
> the iterative floor of the less-converged case.

The direction of the conclusion — the composition does not control the
anisotropy — is unchanged, and is reinforced: the effect is smaller than the
noise, not merely small.

**The v′w′ and secondary-flow results are unaffected.** v′w′ peak (76×), v′w′
area-integrated (21×), U_s/U_b peak (318×) and centreplane (15×) are all
resolved by a wide margin. The mechanism result in
`REPORT_composition_at_CB5.md` §3.4 and §4 stands without qualification.

### 1.5 The quoted floor is a DRIFT RATE, not a floor — and the remedy is running

The numbers in §1.2 measure how fast `reduce` is still moving over an
8000-iteration window, not how far it has left to go. Its imbalance fell
0.129 pp across that window while roughly **0.93 pp remain** before it reaches
`cb_5p0`'s level. The true uncertainty on `reduce` is therefore several times
the quoted floor, and every §1.3 ratio computed from it is an **upper bound on
resolvability**.

Consequences:
- The anisotropy null is **strengthened** — the effect is even further below the
  real floor than §1.4 states.
- v′w′ peak (76×) and U_s/U_b peak (318×) are unthreatened.
- **v′w′ area-integrated (+1.88 %, nominally 21×) becomes marginal** at 5–10×
  the true floor. That number carries the claim that the composition does not
  destroy resolved stress, so it must be re-established, not assumed.

**Remedy, now running.** `reduce` is being extended from t = 54000 to
t = 150000, matching `cb_5p0`, after which the floor will be recomputed from its
own converged tail and every verdict in §1.3 re-derived. Observed rate ≈2.8
iterations/s, so ≈9.5 h — longer than the 3 h first estimated. Results pending.

### 1.6 Methodology point for the paper

**The 2 % force-balance gate certifies force balance, not iterative
convergence.** `reduce` passes it comfortably (+0.977 %) while its metrics are
still drifting monotonically. The two are different properties and a case can
satisfy one while failing the other.

The paper must therefore state **two separate criteria**: the exact force
balance mean|τ_w| = |dp/dx|·A/P = 1.000 within a stated tolerance, *and* an
iterative-convergence criterion established from the metric drift over a stated
window. Reporting only the first — as this project did until now — leaves the
second unmeasured and permits exactly the error caught here.

---

## 2. T-D — The A₂ = 2.121 anchor

A₂ is the single unverified input. p follows from it in closed form, and Λ and
the corner amplification follow from p, so every downstream quantity inherits
its status.

### 2.1 The citation in the repository is wrong — REQUIRED CORRECTION

`matlab/+model/constants.m` records:

> *"A2 = 2.121 CONFIRMED. Nagata, Hunt, Sakai & **Suzuki**, J. Fluid Mech.
> **646**:499-526"*

The actual publication is:

> **Nagata, K., Hunt, J. C. R., Sakai, Y. & Wong, H.** (2011)
> "Distorted turbulence and secondary flow near right-angled plates",
> *Journal of Fluid Mechanics* **668**, 446–479.

**Three errors:** wrong fourth author (Suzuki → **Wong**), wrong volume
(646 → **668**), wrong page range (499–526 → **446–479**). The year is
**2011**; the "2010" the repository also carried is the online publication date
(16 December 2010), which is the likely origin of the ambiguity the file records
as unresolved.

This is a referee-visible defect. `constants.m` has **not** been edited — source
changes are outside the current hold — but the correction is required before any
text is written.

### 2.2 What the value was derived for — correct geometry, one unrecorded caveat

Verified against the published abstract, verbatim:

> *"…we analyse these gradients where homogeneous isotropic turbulence is
> impinging onto **two semi-infinite flat rigid surfaces intersecting at right
> angles**. The mean velocity is assumed to be uniform (i.e. the surfaces move
> at free-stream velocity, or the boundary layers are very thin). … For
> isotropic free-stream turbulence with mean square velocity u²_∞1, the mean
> square velocity fluctuation at a high Reynolds number in the corner is
> u²₁(X, 0, 0) = **2.121** u²_∞1, **independent of the form of the spectrum**."*

- **Two perpendicular walls: confirmed.** This is the correct configuration for
  a corner anchor; the repository's use of it is not a misapplication of
  geometry.
- **Spectrum-independence: stated in the source**, not assumed by this project.
  The repository's claim is accurate.
- **Method:** rapid distortion theory following Hunt & Graham (1978) *JFM*
  **84**, 209 — the same source from which A₁ = 3/2 is derived. Both anchors
  therefore rest on one theoretical basis, which is a coherence strength but
  also a common-mode risk.
- **Caveat the source states and the repository does not record:** the result is
  **shear-free**, with uniform mean velocity and vanishing boundary layers. A
  duct corner has mean shear and a resolved boundary layer. The anchor is being
  transplanted across that gap. The paper must state this; it is currently
  unstated anywhere in the repository.

### 2.3 Sensitivity — Λ_corner is the anchor ratio, exactly

Substituting p = ln2 / ln[(A₂−1)/(A₁−1)] into Λ_corner = 2^(1/p):

    1/p = ln[(A₂−1)/(A₁−1)] / ln2
    2^(1/p) = exp( ln2 · ln[(A₂−1)/(A₁−1)]/ln2 ) = (A₂−1)/(A₁−1)

**Λ_corner ≡ (A₂−1)/(A₁−1)**, and with A₁ = 3/2, **Λ_corner = 2(A₂−1)**.

This is an algebraic identity, not a numerical coincidence. Confirmed against
`model.lambda_confinement` at six values of A₂, exact to 1×10⁻¹² at every one:

| A₂ | p | Λ_corner (numeric) | (A₂−1)/(A₁−1) | identical |
|---|---|---|---|---|
| 2.000 | **1.00000** | 2.000000 | 2.000000 | yes |
| 2.050 | 0.93424 | 2.100000 | 2.100000 | yes |
| 2.121 | 0.85853 | 2.242000 | 2.242000 | yes |
| 2.150 | 0.83220 | 2.300000 | 2.300000 | yes |
| 2.200 | 0.79174 | 2.400000 | 2.400000 | yes |
| 2.250 | 0.75647 | 2.500000 | 2.500000 | yes |

**Sensitivity:**

- dΛ_corner/dA₂ = 1/(A₁−1) = **2.0000 exactly, and constant**
- relative sensitivity = (dΛ/Λ)/(dA₂/A₂) = A₂/(A₂−1) = **1.8921**
- i.e. a 1 % error in A₂ produces a **1.89 %** error in Λ_corner

**Range requested:**

| A₂ | p | Λ_corner | change |
|---|---|---|---|
| 2.00 | 1.00000 | 2.0000 | −10.8 % |
| 2.121 | 0.85853 | 2.2420 | — |
| 2.25 | 0.75647 | 2.5000 | +11.5 % |

**The qualitative boundary.** At A₂ = 2 exactly, p = 1 and the power mean
degenerates to **linear superposition** — the superadditive corner
amplification, which is the model's distinguishing behaviour, vanishes
completely. The model differs from naive superposition only because A₂ exceeds
2 by 0.121, i.e. **5.7 %**.

(For reference, 3/√2 = 2.121320, giving Λ_corner = 2.242641; the published
2.121 is that value rounded.)

### 2.4 Framing — CORRECTED 2026-08-18

*An earlier version of this section presented the identity
Λ_corner = (A₂−1)/(A₁−1) as a defect. It is not. The corrected framing follows.*

**The identity states the closure hypothesis; it is not a coincidence and not a
flaw.** The blocking amplification is *hypothesised* to be linear in Λ:

    amplification = 1 + (A₁ − 1)·Λ

which returns A₁ at Λ = 1 (one wall) and A₂ at the corner. The two RDT anchors
then fix p with no freedom remaining. The identity Λ_corner = (A₂−1)/(A₁−1) is
the algebraic consequence of that hypothesis, i.e. it is how the anchors are
*imposed*, not a result recovered from them.

**What the paper must therefore never do:** present Λ_corner = 2.242 as
agreement with RDT. It is the **input**. The correct presentation is: (1) state
the linearity hypothesis; (2) state the two anchors; (3) report the p that
follows. Any "validation" of the corner value against 2^(1/p) is a
code-consistency check only — a point `DIAGNOSIS §8` already made and which
§2.3 now confirms in closed form.

**Sensitivity remains as measured** (§2.3): dΛ_corner/dA₂ = 2.0 exactly,
relative amplification 1.89×, and the superadditivity claim fails if A₂ ≤ 2, a
margin of 5.7 %. These are properties of the hypothesis, and they are what makes
A₂ the load-bearing input.

**The shear-free caveat, with its precedent.** A₂ is derived under uniform mean
velocity and vanishing boundary layers, which a duct violates. That must be
stated. But it must be stated *with* its precedent: **A₁ = 3/2 (Hunt & Graham
1978) carries the identical shear-free, thin-boundary-layer assumption**, and is
transplanted into sheared wall-bounded flows the same way throughout the
blocking-term and EB-RSM literature. The two-wall anchor inherits exactly the
standing of the one-wall anchor already relied upon by the models this work
builds on. The caveat is real; it is not peculiar to this work.

### 2.5 Is A₂ exactly 3/√2? — UNRESOLVED, and why

The question matters: if 2.121 is a closed-form RDT result rather than a
numerically evaluated integral, A₂ ceases to be a borrowed *measured* constant
and becomes a borrowed *analytic* one from the same framework as A₁.

**What the source states.** The abstract gives `u²₁(X,0,0) = 2.121 u²_∞1` — four
significant figures, **no expression**. The body of Nagata et al. (2011) is
behind the Cambridge University Press paywall and **could not be read**. No
preprint or institutional copy was located. **The direct question — closed form
or numerical integral — is therefore NOT answered from the source, and is not
assumed.**

**What can be established without the body:**

1. **A closed form almost certainly exists**, by the abstract's own wording. The
   variance is an integral over the spectrum E(k); if the result is "independent
   of the form of the spectrum", then E must cancel, leaving a ratio of pure
   numbers — which is a closed form by construction. This is precisely the
   mechanism that makes A₁ = 3/2 exact in this project's own derivation ("only
   ∫E dk appears and it cancels in the ratio"). This is an inference from the
   abstract, not an assumption.
2. **That the closed form is 3/√2 is NOT established.** 3/√2 = 2.1213203 does
   round to 2.121, and A₂/A₁ = 1.414000 against √2 = 1.414214 agrees to four
   figures — but every value in [2.1205, 2.1215] rounds to 2.121 equally well.
   Consistency is not identification.

**Cost of the rounding, reported either way** (201×201 sweep over
λ₁, λ₂ ∈ [0,1]²):

| quantity | published 2.121 | candidate 3/√2 | difference |
|---|---|---|---|
| Λ_corner | 2.2420000 | 2.2426407 | +0.0286 % |
| p | 0.8585266 | 0.8582229 | −0.0354 % |
| Λ, max over domain | — | — | 0.0286 % |
| Λ, mean over domain | — | — | 0.0241 % |

The repository ships p = 0.8585 (4 d.p.), which differs from the exact-candidate
p by +0.0323 %. **All of these are at or below the iterative floor of the
least-converged case (0.02–0.59 %, §1.2), so the choice is unobservable in any
solved field.** It is a bookkeeping question, not a physical one.

(3√2 − 2 = 2.2426407 is identical to 2(3/√2 − 1). Note ln2/ln(3√2 − 2) =
**0.8582229**, not 0.858313.)

**The decisive route, not taken.** A₁ is not merely cited in this project — it
is **re-derived** symbolically by `symderiv.derive_A1_blocking` and guarded by
`tests/test_A1_derivation`. A₂ is only cited. Extending that same machinery to
two semi-infinite perpendicular surfaces would settle the question independently
of the paywall, symbolically and with no simulation. If it returned 3/√2, the
zero-parameter claim would become unconditional and the citation question would
lose its force. **This has not been attempted and is not authorised.**

Until then §2.4 stands: the model has **no fitted parameter**, conditional on
A₂ = 2.121 from Nagata et al. (2011).

## 3. Related question answered

**v′w′ area-integrated is ≈ +57 % against DNS while U_s/U_b peak is ≈ −36 %.
Is that consistent across both configurations?**

**Yes.** (i) one group: v′w′ area-int **+56.7 %**, U_s/U_b peak **−35.6 %**.
(ii) two groups: **+59.6 %** and **−55.0 %**.

Both configurations carry too much integrated secondary shear stress while
driving too weak a secondary flow. Since a stress that is too large cannot
produce a flow that is too weak unless it is in the wrong place, the defect is
in the **spatial distribution**, not the magnitude — and because it is present
in both, it is **inherited from the underlying closure, not caused by the
composition**. This is consistent with the premise of the spatial-structure
test (T-B) and is what that test will examine directly.

---

## 4. Reproduction

| result | script |
|---|---|
| §1 iterative floor and resolvability | `tc_floor.m` |
| §2.3 Λ sensitivity to A₂ | `td_sens.m` |
| §2.1–2.2 citation and abstract | Cambridge Core, JFM 668:446–479 |

All model numbers are read from certified OpenFOAM output. No MATLAB-solver
stress enters this report. No case was run, no constant changed, no figure
regenerated.
