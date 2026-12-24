# Stage A — symbolic derivation of Lambda

Requires the **Symbolic Math Toolbox**. These files were NOT executed during
repository construction (no MATLAB licence was available in that environment),
so they are structurally complete but **untested**. Run `check_corner_limit`
first; it is the gate for everything downstream.

Order of execution:

1. `build_rdt_kernel`   — set up the Hunt & Graham (1978) blocking kernel
2. `derive_lambda`      — obtain Lambda for one and two perpendicular walls
3. `check_corner_limit` — verify against Nagata et al. (2010): 2.121
4. `export_lambda_fun`  — emit a fast numeric `lambda_fun.m` via `matlabFunction`
5. `emit_latex`         — write the derivation into `docs/derivation/`
