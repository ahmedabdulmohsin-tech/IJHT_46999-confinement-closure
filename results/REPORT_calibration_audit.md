# Calibration audit of the blocking coefficient C_B

**Scope.** This report covers the provenance and validity of the blocking
coefficient C_B only. It does not cover the aspect-ratio sweep, the
Re_τ ≈ 2000 case, the damping-matched control, or the duct experiment; all of
those are on hold pending the outcome recorded here.

**Date:** 2026-08-18
**Solver:** OpenFOAM v2306, `confinementRSM` (bases: EBRSM, SSG, LRR)
**A priori pipeline:** MATLAB R2024a, `matlab/+calib`, `matlab/+apriori`, `matlab/+model`
**DNS:** Pirozzoli, Modesti, Orlandi & Grasso (2018) *J. Fluid Mech.* **840**:631–655 (`SD_Re1000`, Re_τ = 1052)

---

## Summary of findings

1. **Λ is normalised identically** in the a priori pipeline and in
   `confinementRSM.C`. There is no normalisation bug. (§1)
2. **The published C_B = 2.0380 IS reproducible** — exactly, at sampling
   stride 4. Its provenance is now established. (§4)
3. **The a priori procedure is nevertheless not a valid way to calibrate this
   coefficient**, because it holds k fixed while the coefficient's dominant
   effect is on k. C_B = 5 beats C_B = 2.0380 on the a priori objective's own
   functional once the model is actually solved. (§2)
4. **The stated reason for withdrawing C_B = 2.2951 was wrong.** It was not
   "fitted through a defective solver"; it is the same a priori procedure at a
   coarser sampling. The record is corrected in §3.
5. **C_B for the LRR base does not converge** and is not quotable. (§4)

The practical consequence: **no a priori C_B — 2.0380, 2.2951, or any future
value — can be defended as the calibrated coefficient for this term.**

---

## 1. Normalisation consistency — Λ is identical, no bug

Verified line by line across all three implementations.

| element | `matlab/+model` | `confinementRSM.C` | match |
|---|---|---|---|
| blocking measure | `lam = min(max(1−α^nExp,0),1)` | `min(max(1−pow(a,n),0),1)` (:396) | ✓ |
| composition | `Λ = (Σ lam^p)^(1/p)` | `pow(sum, 1/p)` (:440) | ✓ |
| per-wall weights | `wgt = lam^p / Σ lam^p` | `wgt[w] = pow(lam,p); wgt[w] /= wSum` (:473–479) | ✓ |
| prefactor | `C_B·Λ·ε/k` | `CB_*Lam*wgt[w]*epsOk` (:521) | ✓ |
| bracket | `Rn_a n_b + Rn_b n_a − ½R_nn(n_a n_b + δ_ab)` | `twoSymm(R & nn) − 0.5*Rnn*(nn + I)` (:518) | ✓ |
| single-wall limit | Λ = lam, weight = 1 | identical | ✓ |

`apriori/solve_asm.m:84–85` and `solver1d2d/duct_rsm.m:163–164` both use the
normalised weights, so the historical double-counting defect (passing raw
`lam_w` instead of `lam_w/Σ`) is absent from the a priori path as well as the
solver. Same definition, same limits, same units, same single-wall convention.

**There is no scale difference between the two implementations of Λ.**

---

## 2. The a priori procedure is structurally invalid for this coefficient

### 2.1 First hypothesis, tested and refuted

A natural explanation for the a priori optimum (≈2.0–2.25) disagreeing with the
duct (best near 5) is that the two score different quantities: `calib.objective`
fits the dimensionless b_ij = R_ij/(2k) − δ_ij/3, while `F_anisotropy` reads the
dimensional R₂₂ − R₃₃ = 2k(b₂₂ − b₃₃). The second carries the turbulent kinetic
energy; the first divides it out.

Measured on the certified fields, **one wall group throughout** so the
functional form is identical to EB-RSM's wall term and only C_B differs
(Re_τ = 1000, 120 × 120, y⁺ = 0.5675):

| configuration | peak R₂₂−R₃₃ | err | peak b₂₂−b₃₃ | err | peak k |
|---|---|---|---|---|---|
| DNS | 1.8095 | — | 0.25688 | — | 5.4430 |
| EB-RSM (stock), t = 50000, imb +1.261 % | 1.7539 | −3.1 % | 0.16495 | −35.8 % | 5.8153 |
| 1 group, C_B = 2.038, t = 31443, imb +0.117 % | 0.9999 | −44.7 % | 0.12774 | −50.3 % | 4.3451 |
| 1 group, C_B = 5, t = 54000, imb +0.98 % | 1.7501 | −3.3 % | 0.16496 | −35.8 % | 5.8006 |

C_B = 2.038 is worse on **both** scales. The hypothesis is refuted: the two
criteria are not measuring different things.

### 2.2 The a priori objective, evaluated on the solved fields

A peak of one component is not the objective. `calib.objective` minimises the
area-weighted, per-component-normalised residual over all six components of
b_ij. Applying exactly that functional to the certified OpenFOAM fields (DNS
interpolated to the 120 × 120 model grid) puts both calibrations on one metric:

| configuration | SSQ (all 6 components) | SSQ (b₂₂ − b₃₃) |
|---|---|---|
| EB-RSM (stock) | 1.293401 | 0.000298 |
| 1 group, **C_B = 2.038** | **1.391935** | **0.000633** |
| 1 group, **C_B = 5** | **1.295541** | 0.000299 |

**C_B = 5 beats C_B = 2.038 on the a priori objective itself** — 7.4 % lower
overall and 2.1× lower on b₂₂ − b₃₃. The a priori procedure returns ≈2.0 for a
coefficient that its own metric prefers at 5 once the model is solved.

### 2.3 The mechanism — CORRECTED 2026-08-18

*The mechanism first written here was wrong and is replaced. The verdict is
unchanged; the route by which it arises is not.*

**What was written:** that φ_ij,B "enters the Reynolds-stress equation as a
linear sink (`confinementRSM.C:778`), so its first-order effect is on the
energy." **Both halves are wrong.**

1. **φ_ij,B is trace-free.** The blocking bracket satisfies
   tr = 2R_nn − ½R_nn(1+3) = 0, stated at `confinementRSM.C:515` and verified.
   Since k = ½tr(R) (`:806`), **the term contributes exactly zero to k
   directly.** It is purely redistributive.
2. **`:778` is not a net sink.** It is the blocking contribution to `SpR`,
   which is a *deferred correction*: subtracted implicitly at `:788` and added
   back explicitly at `:793`, so the two cancel exactly at convergence
   (`:748-750`). `SpR` changes matrix conditioning, never the converged
   solution.

**The correct mechanism.** φ_ij,B redistributes among stress components at
fixed trace. That changes R₁₂ (and the normal stresses), which changes the
production P = −R_ij ∂U_i/∂x_j, which changes k. The effect on the energy is
therefore **second order but dominant**, arriving through production rather
than directly.

`apriori.solve_asm` severs exactly that loop: it holds k at the DNS value *and*
injects DNS mean gradients, so the redistribution → production → energy
feedback cannot act at all. The a priori test is blind to the term's dominant
route of influence.

The magnitude of what is suppressed, measured on certified fields:

- peak k: DNS 5.4430; C_B = 5 → 5.8006 (+6.6 %); C_B = 2.038 → 4.3451 (−20.2 %)

**Verdict: not a normalisation bug, and not a difference of quantity. The a
priori calibration procedure is mismatched to this coefficient — it fixes the
variable that carries the coefficient's dominant effect, and it supplies the
mean gradients that would otherwise transmit it.** This applies to C_B(SSG),
C_B(LRR), and any future a priori value, at any sampling density.

---

## 3. Correction to the project record — the origin of C_B = 2.2951

`results/DIAGNOSIS_secondary_flow_mechanism.md:145` states:

> *"C_B = 2.2951 was fitted through an earlier, defective solver (see §8)."*

**That attribution is wrong, and it is corrected here.** A wrong withdrawal
reason closes an investigation that should have stayed open, which is why it is
recorded explicitly rather than dropped.

- **The a priori calibration does not use the OpenFOAM solver at all.** It runs
  `apriori.solve_asm`, a pointwise algebraic balance with DNS gradients, k and ε
  injected. None of the §8 solver defects can reach it by that route.
  `run/squareDuct/constant/turbulenceProperties` records the origin correctly:
  *"The AR = 1 a priori calibration returns CB = 2.2951 with p = 0.8585."*
- **Partial defence of the original reason.** Three §8 defects do reach the a
  priori path indirectly: the length-scale constants C_L/C_η and the
  elliptic-blending equation form both enter through `dnsio.to_apriori_struct`'s
  α solve, and the mean-rotation sign enters through `model.phi_SSG`. A
  corrected-code re-run could therefore legitimately move the value.
- **What the measurement shows.** Current, corrected code returns **2.2514** at
  stride 8 and **2.0380** at stride 4 (§4). The published 2.2951 sits 1.9 % from
  the stride-8 value and 12.6 % from the stride-4 value.

**Corrected statement for the record:** C_B = 2.2951 and C_B = 2.0380 are the
same a priori procedure evaluated at different sampling densities, with a
possible additional contribution from the pre-correction length-scale constants.
Neither was invalidated by a defective solver. Both are superseded — not because
one was computed wrongly, but because the procedure that produced them is
invalid for this coefficient (§2).

Git history cannot arbitrate: the repository contains only two commits, both
post-dating this work. The provenance above is established from the source, the
case dictionaries and the reproduction in §4.

---

## 4. Sampling-stride dependence of the a priori C_B

`calib.objective`'s header claims that area weighting keeps the result stable to
0.5 % under changes of sampling stride. That claim is measured here rather than
trusted. Case `SD_Re1000`, two wall groups, p = 0.8585 fixed, C_B the only free
parameter, RDT corner anchor satisfied to 0.0000 at every point.

| stride | points | C_B(SSG) | C_B(LRR) | ratio LRR/SSG | wall time (s) |
|---|---|---|---|---|---|
| 8 | 1,024 | 2.2514 | 4.1439 | 1.841 | 306 |
| 4 | 4,096 | **2.0380** | 6.3411 | 3.111 | 925 |
| 2 | 16,384 | 2.0598 | 5.5098 | 2.675 | 4,240 |

### 4.1 The published value is reproduced exactly

**C_B(SSG) at stride 4 is 2.0380 — the published value, to four decimal places.**
The provenance of the published constant is therefore established: it is the a
priori fit on `SD_Re1000` with Φ^H = SSG, two wall groups, at sampling stride 4.
This closes the reproducibility gap noted earlier (no script in the repository
performs the calibration).

### 4.2 Convergence verdict for SSG: converged to ≈2.05, stride 8 discarded

Successive differences: f(4) − f(8) = −0.2134; f(2) − f(4) = +0.0218.

The differences **change sign**, so the sequence is oscillatory rather than
monotone and a **Richardson extrapolation is not defensible** — the same
verdict class as the grid-convergence study already recorded as indeterminate.
Reporting a formal observed order here would be misleading (the naive
computation gives p = 3.29 from the magnitude ratio alone, which the sign change
invalidates).

What can be stated: stride 8 is too coarse and is discarded (+10.5 % against
stride 4). The two finest samplings agree to **1.07 %**, giving

> **C_B(SSG) = 2.05 ± 0.01** (strides 4 and 2)

So `calib.objective`'s "stable to 0.5 %" claim is **not** met at stride 8
(+10.5 %) but is nearly met between strides 4 and 2 (1.07 %). The header
overstates the stability at coarse sampling.

**Cost of the stride-1 reference.** 65,536 points. The ASM is pointwise, so cost
is linear in N; stride 2 took 4,240 s for both models, projecting to ≈4.7 h for
stride 1. **It has not been run, and is not recommended**, because §2 shows a
perfectly converged value from this procedure would still be the wrong number.
Spending 4.7 h to refine a quantity whose defining objective is invalid is not a
good use of the budget; if the procedure is repaired, the stride-1 reference
should be computed against the repaired objective instead.

### 4.3 Convergence verdict for LRR: NOT converged, not quotable

C_B(LRR) goes 4.1439 → 6.3411 → 5.5098. The differences change sign and the
spread across the three samplings is ±26 %. There is no convergence and **no
LRR value may be quoted**. The LRR/SSG ratio (1.84, 3.11, 2.68) is
correspondingly meaningless and is not reported as a result.

No LRR case has been run.

---

## 5. Consequences and current holds

**Established:**

- Λ is implemented consistently; the model code is not at fault (§1).
- The published C_B = 2.0380 is reproducible and its provenance is now known (§4.1).
- C_B = 2.2951 was withdrawn for a false reason; corrected (§3).
- The a priori calibration procedure cannot set this coefficient (§2).

**Open, and blocking:**

- **How C_B should be determined.** The a priori route is invalid for a term
  whose leading effect is on the energy. An a posteriori calibration against
  solved fields is the obvious alternative but has not been specified, costed or
  authorised, and would change the paper's calibration methodology.
- **Which C_B the paper should use.** On the duct evidence, C_B = 5 with one
  wall group is the best-performing configuration on every anisotropy measure —
  but at one wall group with C_B = 5 the closure **is** EB-RSM
  (`tests/test_ebrsm_reduction`), so that is not a new model. This is the central
  difficulty and it is not resolved by anything in this report.

**On hold, untouched:** the aspect-ratio sweep, Re_τ ≈ 2000, the damping-matched
control (stopped at t = 17463), the duct experiment, all figure regeneration, and
the LRR calibration.

The two Re_τ = 1000 channel cases created earlier reached their end time
(t = 120000) before the hold and are available; note that a plane channel has one
wall pair, so the multi-wall composition is inert there by construction and those
cases constrain the wall-normal profile only.

---

## 6. Reproduction

| result | script |
|---|---|
| §2.1 dimensional vs dimensionless anisotropy | `t0_scale.m` |
| §2.2 a priori objective on certified fields | `t0_objective.m` |
| §4 stride study | `calib_stride.m` |

All read certified OpenFOAM output (force balance ≤ 2 %) or the published DNS
file. No MATLAB-solver stress enters any number in this report.
