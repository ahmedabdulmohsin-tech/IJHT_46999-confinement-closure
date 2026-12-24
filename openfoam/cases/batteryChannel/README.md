# batteryChannel case

Not populated. Build it from the `channel` template once that case is verified
against the MATLAB reference solver.

Notes specific to `batteryChannel`:

- The model currently solves **one** `alphaEB` field, so `Lambda` collapses to
  the single-wall blocking measure. In a duct corner that is wrong, and it is
  the reason Table T7 (the aspect-ratio sweep) cannot yet be produced. See the
  comment block in `openfoam/src/confinementRSM/confinementRSM.C` for the two
  routes to per-direction blocking measures.
- Integrate to the wall; do not use wall functions. Reif & Andersson (2002,
  *Flow Turbul. Combust.* 68:41-61) argue specifically against them for this
  flow, and their diagnosis of the v'w' failure is what this model targets.
- Expect heavy under-relaxation. Start from the `channel` `fvSolution` values
  and lower `R` and `epsilon` first if it diverges.
