# The multi-wall composition at the inherited coefficient C_B = 5

**Scope.** The square-duct composition test at C_B = 5, three verification items
that had to be settled before it, and the corrections they force on two earlier
reports. Not covered, and untouched: the aspect-ratio sweep, Re_τ ≈ 2000, the
damping-matched control, all figure regeneration, all LRR work.

**Date:** 2026-08-18
**Solver:** OpenFOAM v2306, `confinementRSM`, base model EB-RSM
**DNS:** Pirozzoli, Modesti, Orlandi & Grasso (2018) *J. Fluid Mech.* **840**:631–655

---

## 0. The model now contains no fitted coefficient

C_B is no longer calibrated. It is **inherited** from EB-RSM's published
wall-term constant, on the strength of the reduction identity: with one wall
group the blocking term *is* EB-RSM's wall term, so its coefficient is EB-RSM's.

| parameter | value | origin |
|---|---|---|
| A₁ | 3/2 | derived symbolically, Hunt & Graham (1978) surface blocking (`symderiv.derive_A1_blocking`, guarded by `tests/test_A1_derivation`) |
| A₂ | 2.121 | Nagata, Hunt, Sakai & Suzuki, *J. Fluid Mech.* **646**:499–526, spectrum-independent |
| n | 3 | elliptic-blending convention; makes the reduction exact |
| p | 0.8585 | **analytic**, p = ln2 / ln[(A₂−1)/(A₁−1)] |
| C_B | 5 | **inherited** from EB-RSM (Manceau & Hanjalić) |

**p is not fitted, verified from source.** `symderiv.solve_p_from_anchors` is a
closed-form expression with no optimiser. `calib.pack_params` defaults the free
set to `{'CB'}` alone and no caller in the repository ever frees p; its header
states p "is a theoretical result, not a fitting parameter".

Three caveats a referee is entitled to:

1. `model.constants` ships `C.blocking.p = 2.0` as a **deliberate placeholder**
   that `symderiv.check_corner_limit` is designed to fail, so p = 0.8585 must be
   set explicitly per case. The value actually used must be read from each
   case's dictionary, not assumed. (This is done in §3.)
2. `CLAUDE.md` still marks the single-wall amplification UNVERIFIED, while
   `constants.m` now records A₁ = 3/2 as *derived*. These two statements are in
   tension and a human must reconcile them.
3. The Nagata et al. citation year is unresolved in this repository (2010 vs
   2011; JFM vol. 646 matches 2010). A human must settle it.

The a priori pipeline, the sampling-stride study and the bootstrap are retained
as an **appendix justifying why no calibration was performed** — see
`REPORT_calibration_audit.md` §2.

---

## 1. Verification item (a) — φ_ij,B is trace-free

**Confirmed from source.** The blocking bracket satisfies

    tr = 2 R_nn − ½ R_nn (1 + 3) = 0

stated at `confinementRSM.C:515` and verified by expansion. Since k = ½ tr(R)
(`:806`), **φ_ij,B contributes exactly zero to k directly.** The term is purely
redistributive.

This falsifies the mechanism given in `REPORT_calibration_audit.md` §2.3, which
claimed φ_ij,B "enters the R equation as a linear sink, so its first-order
effect is on the energy". Two errors:

- φ_ij,B is trace-free, so it cannot change k directly at all.
- `confinementRSM.C:778` is the blocking contribution to `SpR`, but `SpR` is a
  **deferred correction** — subtracted implicitly at `:788`, added back
  explicitly at `:793` — so it cancels exactly at convergence and affects only
  matrix conditioning, never the solution (`:748–750`).

**Corrected mechanism, same verdict.** φ_ij,B redistributes among components at
fixed trace → changes R₁₂ → changes production P = −R_ij ∂U_i/∂x_j → changes k.
Second order, but dominant. `apriori.solve_asm` holds k at the DNS value *and*
injects DNS mean gradients, severing exactly that loop, so the a priori test is
blind to the term's dominant route of influence. §2.3 of the calibration audit
has been corrected in place.

---

## 2. Verification item (b) — the +9.34 % U_b figure was a t = 8000 artifact

`REPORT_calibration_audit.md` §2.3 quoted "U_b error +9.34 % at C_B = 5" from
`DIAGNOSIS §4`, which conflicts with `F_model_comparison` showing EB-RSM at
≈ +0.5 % — and at one wall group with C_B = 5 the two models are the same thing.

**Traced.** `DIAGNOSIS §2` states its numbers are taken "both at **8000
iterations**", and §4's table comes from that same state. It is not a different
solver and not an uncertified variant of a different case: it is `reduce`,
unconverged. The project rule that no t = 8000 number may be quoted was violated
by my citation of it.

Corroborating detail: `DIAGNOSIS §2` shows stock EB-RSM at U_b = 20.8669 and
`reduce` at 20.8577 — agreeing to 0.04 % *even then*. The reduction always held;
both cases were simply far from convergence.

**Certified values:** stock EB-RSM U_b = 19.0499, (i) 1 group C_B = 5
U_b = 19.0170, difference **−0.173 %**. The withdrawn figure did not affect the
calibration verdict, which rests on the structural argument and on the objective
evaluation, not on U_b.

---

## 3. Verification item (c) and the experiment

### 3.1 Certification

All three configurations already existed and are certified against the exact
force balance mean|τ_w| = |dp/dx|·A/P = 1.000. **No new runs were required.**

| configuration | case | t | imbalance | status |
|---|---|---|---|---|
| EB-RSM (stock) | `EBRSM` | 50000 | +1.261 % | CERTIFIED |
| **(i)** 1 wall group, C_B = 5 | `reduce` | 54000 | +0.977 % | CERTIFIED |
| **(ii)** 2 wall groups, C_B = 5 | `cb_5p0` | 150000 | +0.050 % | CERTIFIED |
| **(iii)** DNS | `SD_Re1000` | — | — | Re_τ = 1052 |

Re_τ = 1000, 120 × 120, y⁺ = 0.5675, Φ^H = EB-RSM, same mesh and forcing.

**A dictionary difference that is provably harmless.** `reduce` ran with
pComp = 2.0 and `cb_5p0` with pComp = 0.8585. For a **single** wall group the
power mean is the identity for *every* p, Λ = (lam^p)^(1/p) = lam — asserted
over p ∈ {0.5, 0.8585, 1, 2, 3.7} by `tests/test_ebrsm_reduction`. So p is
inert in (i) and the pair still differs in exactly one thing: the wall-group
structure.

### 3.2 Reduction check — passes

(i) must equal stock EB-RSM to solver tolerance or the reduction claim fails.
Field-level, area-weighted relative L2 over the full cross-section:

| quantity | relative L2 |
|---|---|
| U | 0.1712 % |
| k | 0.1559 % |
| R₂₂ | 0.1564 % |
| R₂₃ | 0.1058 % |
| U_b | 19.0499 vs 19.0170 → −0.173 % |

The two cases differ in force-balance imbalance by 0.28 pp, which is the scale
of their residual convergence difference. The agreement is at that level.
**The reduction claim holds.**

### 3.3 Full metric set

| quantity | DNS | (i) 1 group | (ii) 2 groups | (i)→(ii) |
|---|---|---|---|---|
| E_diag | 0.068549 | 0.077578 | 0.078167 | +0.76 % |
| E_offdiag | 0.030511 | 0.035438 | 0.035615 | +0.50 % |
| E_total | 0.099060 | 0.113016 | 0.113782 | +0.68 % |
| R₂₂−R₃₃ peak | 1.809514 | 1.750101 | 1.733586 | −0.94 % |
| R₂₂−R₃₃ area-int | 0.400865 | 0.400797 | 0.396181 | −1.15 % |
| b₂₂−b₃₃ peak | 0.256884 | 0.164961 | 0.165023 | +0.04 % |
| b₂₂−b₃₃ area-int | 0.061721 | 0.060406 | 0.060084 | −0.53 % |
| **v′w′ peak** | 0.229196 | 0.244112 | 0.135042 | **−44.68 %** |
| **v′w′ area-int** | 0.029615 | 0.046404 | 0.047276 | **+1.88 %** |
| **v′w′ L2** | 0.039892 | 0.063358 | 0.062922 | **−0.69 %** |
| U_s/U_b peak | 0.021089 | 0.013582 | 0.009485 | −30.16 % |
| U_s/U_b centreplane | 0.011080 | 0.004837 | 0.004892 | +1.14 % |
| barycentric dev, mean | — | 0.03360 | 0.03371 | worse |
| barycentric dev, max | — | 0.06508 | 0.06608 | worse |

**Item (c) answered.** The earlier "composition effect ≤ 0.31 %" was measured
entirely at the now-withdrawn C_B = 2.038. Re-measured at C_B = 5 it is
**≤ 1.15 %** on every anisotropy measure, and the barycentric trajectory
deviation becomes marginally *worse* (0.03360 → 0.03371). The verdict is
unchanged: **the composition does not control the cross-plane anisotropy.**

### 3.4 The central diagnostic: sink/source split of φ_B,23 at C_B = 5

φ_B evaluated exactly as `confinementRSM.C:516–521` builds it, on the certified
fields. The 23-component of the bracket expands, for n = (0, c, s), to

    br₂₃ = (c² + s²) R₂₃ + c·s·[ (R₂₂ + R₃₃) − ½ R_nn ]

which is R₂₃ exactly when the direction is axis-aligned, and at 45° becomes
0.75 R₂₃ + 0.375 (R₂₂ + R₃₃) — dominated by a strictly positive term carrying no
dependence on R₂₃.

| | (i) 1 group | (ii) 2 groups |
|---|---|---|
| sink by cell | 55.26 % | 85.02 % |
| sink by area | 45.88 % | 85.34 % |
| **SOURCE share of \|φ_B,23\|** | **68.78 %** | **2.40 %** |

Compliance resolved by the direction of ∇α:

| \|sin 2θ\| | (i) cells | (i) sink % | (ii) cells | (ii) sink % |
|---|---|---|---|---|
| 0.00 – 0.05 | 9231 | 74.09 % | 9732 | 83.81 % |
| 0.05 – 0.20 | 2057 | 38.16 % | 3764 | 85.02 % |
| 0.20 – 0.50 | 1288 | 17.39 % | 792 | 100.00 % |
| 0.50 – 0.80 | 824 | 10.68 % | — | — |
| 0.80 – 1.00 | 976 | **0.82 %** | — | — |

With one wall group the single α field has corner-rounded level sets whose
gradient sweeps the full 45°, and compliance collapses monotonically to
essentially zero there. With two groups each α depends on a single coordinate,
so **|sin 2θ| never exceeds 0.5 anywhere in the domain** and the direction stays
near axis-aligned by construction.

---

## 4. Verdict

### 4.1 The mechanism claim is CONFIRMED

The pre-registered test was: *if the composition suppresses a spurious corner
source rather than destroying resolved stress, the sink/source split must show
it at C_B = 5, and the area-integrated and L2 metrics must not degrade the way
the peak does.*

Both conditions are met:

- the source share of |φ_B,23| falls from **68.78 % to 2.40 %**;
- v′w′ peak falls 44.68 %, while area-integrated **rises 1.88 %** and L2 changes
  by **−0.69 %** — neither degrades.

**The multi-wall composition removes a spurious, corner-localised v′w′ source
that the single-α formulation generates. It does not destroy resolved secondary
shear stress.** This is a field-level mechanism result, not an inference.

### 4.2 The predictive claim is NOT supported, and this must not be softened

Confirming the mechanism does not make the model agree better with DNS:

| against DNS | (i) 1 group | (ii) 2 groups |
|---|---|---|
| v′w′ peak | +6.5 % | **−41.1 %** |
| v′w′ area-int | +56.7 % | +59.6 % |
| v′w′ L2 | +58.8 % | +57.7 % |
| U_s/U_b peak | −35.6 % | **−55.0 %** |
| R₂₂−R₃₃ peak | −3.3 % | −4.2 % |

On the integral v′w′ metrics the two are tied at ≈ +58 %. On the peak and on
secondary-flow intensity the **one-group form is closer to DNS**.

The correct reading: **the single-α form obtains a nearly correct v′w′ peak for
the wrong reason** — through a spurious corner source that constitutes
two-thirds of the term's magnitude. Removing that source exposes that the
underlying closure under-predicts the peak by 41 %. Right answer, wrong
mechanism.

### 4.3 What may be claimed

Defensible on this evidence:

> Within a fixed elliptic-blending framework and a fixed homogeneous
> pressure-strain model, Λ(α₁, α₂) is a multi-wall composition rule for the
> wall-redistribution term that introduces no fitted coefficient, reduces
> identically to the standard single-wall term, and eliminates a spurious
> corner source of secondary shear stress that the single-α formulation
> produces.

Not defensible on this evidence: any claim that the composition improves
agreement with DNS for secondary flow, secondary shear stress, or cross-plane
anisotropy in a square duct. It does not.

---

## 5. Status of related claims

| claim | status |
|---|---|
| reduction to EB-RSM at one wall group, C_B = 5 | **verified**, field-level, ≤ 0.18 % |
| model contains no fitted coefficient | **verified** from source, with three caveats (§0) |
| composition removes a spurious corner source | **verified**, 68.78 % → 2.40 % |
| composition improves cross-plane anisotropy | **refuted**, ≤ 1.15 % at C_B = 5 |
| composition improves v′w′ or secondary flow vs DNS | **refuted** |
| a priori calibration of C_B | **withdrawn** as a method (`REPORT_calibration_audit.md` §2) |
| aspect-ratio behaviour (AR ≥ 3) | **open** — the remaining opportunity, on hold |

---

## 6. Reproduction

| result | script |
|---|---|
| §3 all metrics, reduction check, sink/source split | `cb5_experiment.m` |
| §1 trace-free verification | source inspection, `confinementRSM.C:515`, `:806` |
| §2 t = 8000 trace | `results/DIAGNOSIS_secondary_flow_mechanism.md` §2, §4 |

Every model number is read from certified OpenFOAM output. No MATLAB-solver
stress enters this report. `run_all_tests` passes 9/9.
