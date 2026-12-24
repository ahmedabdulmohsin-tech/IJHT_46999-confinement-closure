function [P, Pk] = production(R, S, Om)
%PRODUCTION  Exact Reynolds-stress production tensor.
%
%   P_ij = -( R_ik dU_j/dx_k + R_jk dU_i/dx_k )
%   expressed through S_ij and W_ij so that only invariant inputs are needed.
%
%   INPUT  R [Nx6] Voigt, S [Nx6] Voigt strain, Om [Nx3] (w12, w13, w23)
%   OUTPUT P [Nx6] Voigt, Pk [Nx1] = 0.5 P_kk
%
%   Vectorised with pagemtimes (R2020b+). The per-node loop this replaces was
%   the dominant cost of the 2-D duct solver - it runs once per node per
%   iteration, and phi_SSG calls it again internally. The arithmetic is
%   unchanged; agreement with the loop version was checked to machine
%   precision on random realizable states before this was committed.

Rf = util.voigt2full(R);
Sf = util.voigt2full(S);
Wf = util.omega2full(Om);

G  = Sf + Wf;                                     % dU_i/dx_j
Pf = -( pagemtimes(Rf, 'none', G, 'transpose') + pagemtimes(G, 'none', Rf, 'none') );

P  = util.full2voigt(Pf);
Pk = 0.5 * sum(P(:,1:3), 2);
end
