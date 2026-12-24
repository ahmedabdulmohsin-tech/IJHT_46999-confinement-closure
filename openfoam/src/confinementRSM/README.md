# confinementRSM (OpenFOAM)

**STATUS: NOT COMPILED, NOT TESTED.** No OpenFOAM installation was available
when this was written. It is a WP5 starting point, not a working library.

## Before you trust it

1. Diff every term against `LRR.C`, `SSG.C` and `EBRSM.C` in *your*
   OpenFOAM version. The `ReynoldsStress<>` API has changed between releases
   (`solveRe`, `kMin_`, `clip` vs `max`).
2. Compile with `wmake libso` and fix what breaks. Expect breakage.
3. Run `openfoam/cases/channel` and compare against
   `matlab/+solver1d2d/channel_rsm.m` on the same `Retau`. **If they disagree,
   the bug is here, not in the model.** That comparison is the reason the
   MATLAB solver exists.
4. Only then move to `squareDuct`.

## The blocking direction and the multi-wall problem

`confinementLambda()` currently uses a **single** `alphaEB` field, so `Lambda`
collapses to the single-wall measure and the power-mean composition is inert.
That is fine for a channel and **wrong for a duct corner**, which is the point
of the model. Table T7 (the aspect-ratio sweep) cannot be produced until this
is fixed. See the comment block in `confinementRSM.C` for the two routes.

## Standing rule

`phi_ij,B` is a **blocking** term. Never re-sign it into a wall-reflection
term. See `CLAUDE.md` at the repository root.
