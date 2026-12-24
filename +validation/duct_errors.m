function E = duct_errors(dataRoot, opts)
%DUCT_ERRORS  Measure gates G5 and G10 on the square duct.
%
%   E = validation.duct_errors()
%
%   Runs solver1d2d.duct_rsm at AR = 1, Re_tau = 1000 with the blocking term
%   ON and OFF and scores it against Pirozzoli et al. (2018), which is the
%   SD_Re1000 case in the registry.
%
%   G5 criteria
%     Usmax_rel_error : |Us_max/Ub (model) - Us_max/Ub (DNS)| / DNS
%     eps2_b23        : does the blocking term improve b_23 specifically?
%                       Reif & Andersson (2002) traced the secondary-flow
%                       failure of near-wall second-moment closures to the
%                       secondary shear stress, so an improvement in an
%                       integral quantity alone does not count.
%   G10
%     clipping_events : realizability projections needed on the CONVERGED
%                       field. A converged solution that needs clipping is not
%                       a converged solution of this model.
%
%   A run that does not converge is NOT scored. The corresponding field is
%   left absent so the gate reports BLOCKED rather than being given a number
%   taken from a still-evolving field.

if nargin < 1 || isempty(dataRoot), dataRoot = 'data'; end
if nargin < 2, opts = struct(); end
if ~isfield(opts,'ny'),      opts.ny = 48;      end
if ~isfield(opts,'maxIter'), opts.maxIter = 6000; end
if ~isfield(opts,'relax'),   opts.relax = 0.02;  end

D = dnsio.load_case('SD_Re1000', dataRoot);
dnsUs = max(sqrt(D.V.^2 + D.W.^2));         % already normalised by U_b

on  = local_run(true,  opts);
off = local_run(false, opts);

E.dnsUsMax = dnsUs;
E.on  = local_pack(on,  dnsUs);
E.off = local_pack(off, dnsUs);

% ---- G5.Usmax_rel_error : only from a converged run --------------------
if on.converged
    E.Usmax_rel_error = abs(on.UsMax_over_Ub - dnsUs)/dnsUs;
    E.clipping_events = on.nClipped;              % G10
end

% ---- G5.eps2_b23 : needs BOTH runs converged --------------------------
if on.converged && off.converged
    e_on  = local_eps2_b23(on,  D);
    e_off = local_eps2_b23(off, D);
    E.eps2_b23_on  = e_on;
    E.eps2_b23_off = e_off;
    E.eps2_b23 = e_on < e_off;                    % improvesOverBaseline
end

fprintf('duct_errors: DNS Us_max/Ub = %.5f\n', dnsUs);
fprintf('  blocking ON : conv=%d Us=%.5f (%+.1f%%) clip=%d\n', ...
        on.converged,  on.UsMax_over_Ub,  100*(on.UsMax_over_Ub-dnsUs)/dnsUs,  on.nClipped);
fprintf('  blocking OFF: conv=%d Us=%.5f (%+.1f%%) clip=%d\n', ...
        off.converged, off.UsMax_over_Ub, 100*(off.UsMax_over_Ub-dnsUs)/dnsUs, off.nClipped);
if ~off.converged
    fprintf(['  NOTE: the no-blocking baseline did not converge, so the b_23 ' ...
             'ablation is NOT scored (G5.eps2_b23 stays BLOCKED).\n']);
end
end

% =========================================================================
function o = local_run(blocking, opts)
o = solver1d2d.duct_rsm(solver1d2d.duct_config( ...
      'AR',1,'Retau',1000,'ny',opts.ny,'nz',opts.ny, ...
      'blocking',blocking,'maxIter',opts.maxIter, ...
      'relaxPsi',opts.relax,'relaxOmx',opts.relax,'verbose',false));
end

function s = local_pack(o, dnsUs)
s = struct('converged',o.converged,'residual',o.residual, ...
           'UsMax_over_Ub',o.UsMax_over_Ub,'UsCentre_over_Ub',o.UsCentre_over_Ub, ...
           'UmaxOverUb',max(o.U)/o.Ub,'nClipped',o.nClipped, ...
           'relErr',(o.UsMax_over_Ub-dnsUs)/dnsUs);
end

function e = local_eps2_b23(o, D)
%LOCAL_EPS2_B23  L2 error in b_23 against DNS, on the model's own grid.
%   The DNS field is interpolated ONTO the model grid - the reference is never
%   resampled coarser to flatter the comparison.
yM = reshape(o.y, o.ny, o.nz);  zM = reshape(o.z, o.ny, o.nz);
% The DNS quadrant is published on y,z in [-1,0] (walls at -1, duct centre at
% 0); the solver quadrant is [0,1] (walls at 0). Map wall-to-wall by
% TRANSLATION, y -> 1+y and z -> AR+z. Using abs() would mirror the field, so
% the model wall would be compared against the DNS symmetry plane. The
% translation carries no reflection, so tensor component signs are unchanged.
ARd = max(abs(D.z));
F  = scatteredInterpolant(1 + D.y, ARd + D.z, D.b(:,6), 'linear', 'nearest');
bD = F(yM(:), zM(:));
bM = o.b(:,6);
e  = norm(bM - bD)/max(norm(bD), eps);
end
