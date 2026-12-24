function [Ctil, T] = correlation_Cij(bModel, bDNS, w, labels)
%CORRELATION_CIJ  Component-wise correlation between modelled and DNS b_ij.
%
%   Ctil = apriori.correlation_Cij(bModel, bDNS)        % unweighted
%   Ctil = apriori.correlation_Cij(bModel, bDNS, w)     % area-weighted
%
%   Metric used by Modesti (2020, Theor. Comput. Fluid Dyn. 34) and by
%   Modesti & Pirozzoli (2022, arXiv:2203.07878, their equation 5.10):
%
%       C~ = [ <q q~> - <q><q~> ]
%            / sqrt( (<q^2>-<q>^2) (<q~^2>-<q~>^2) )
%
%   where <.> denotes an average OVER THE DUCT CROSS-SECTION.
%
%   WHY THE WEIGHT ARGUMENT MATTERS.
%   "Average over the cross-section" is an AREA average. DNS duct grids are
%   clustered towards the walls, so a plain average over grid points is not
%   the same quantity - it over-weights the near-wall region by the local cell
%   density. The difference is not academic: on the Pirozzoli square duct,
%   C~b23 comes out -0.063 unweighted on the full 256x256 grid but +0.148 on a
%   uniform stride-4 subset of the same field. A metric that moves that much
%   when you change the sampling is not comparable with a published number.
%
%   Pass w = cell areas (any positive scaling; it is normalised internally) to
%   get the area average the reference papers define. Leave w empty only for a
%   uniform grid, where the two coincide.
%
%   Reported per component because a model can score well on b_12 - which even
%   a linear eddy-viscosity model gets right - while failing completely on
%   b_22 and b_23, the components that actually drive secondary flow.
%
%   OUTPUT Ctil [1 x 6], T = table for T3

if nargin < 3, w = []; end
if nargin < 4 || isempty(labels)
    labels = {'b11','b22','b33','b12','b13','b23'};
end

Ctil = zeros(1,6);
for m = 1:6
    a = bModel(:,m);  d = bDNS(:,m);
    ok = isfinite(a) & isfinite(d);
    if isempty(w)
        ww = ones(sum(ok),1);
    else
        ww = w(ok);
        ww = ww(:);
    end
    ww = ww / sum(ww);

    a = a(ok);  d = d(ok);
    ma = sum(ww.*a);        md = sum(ww.*d);
    va = sum(ww.*(a-ma).^2); vd = sum(ww.*(d-md).^2);
    cv = sum(ww.*(a-ma).*(d-md));

    den = sqrt(va*vd);
    if den > 0
        Ctil(m) = cv/den;
    else
        Ctil(m) = 0;
    end
end
if nargout > 1
    T = array2table(Ctil, 'VariableNames', labels);
end
end
