function T = tab03_apriori(dataRoot, opts)
%TAB03_APRIORI  Table T3: a priori anisotropy correlations vs DNS.
%
%   T = tabs.tab03_apriori()
%
%   Reproduces the assessment style of the reference literature. Modesti &
%   Pirozzoli (2022, arXiv:2203.07878) tabulate the correlation coefficient
%
%       C~ = [<q q~> - <q><q~>] / sqrt( (<q^2>-<q>^2)(<q~^2>-<q~>^2) )   (5.10)
%
%   averaged over the duct cross-section, for each modelling variant (their
%   table 3). Modesti (2020, Theor. Comput. Fluid Dyn. 34) does the same for
%   the anisotropy tensor b_ij, which is the source of the b_22 >= 0.911 and
%   b_23 >= 0.743 targets in validation/targets.json.
%
%   The closure is made to PREDICT b_ij a priori through the weak-equilibrium
%   algebraic-stress relation (apriori.solve_asm) with exact DNS mean
%   gradients, k and epsilon injected. Scoring the modelled pressure-strain
%   against a DNS budget instead would answer a different question and would
%   not be comparable with the published numbers.
%
%   A row whose ASM solve did not converge is reported with its residual and
%   flagged - it is not silently tabulated as if it were a result.

if nargin < 1 || isempty(dataRoot), dataRoot = 'data'; end
if nargin < 2, opts = struct(); end
if ~isfield(opts,'case'),    opts.case    = 'SD_Re1000'; end
if ~isfield(opts,'relax'),   opts.relax   = 0.10;  end
if ~isfield(opts,'maxIter'), opts.maxIter = 20000; end
if ~isfield(opts,'tol'),     opts.tol     = 1e-9;  end

d  = dnsio.to_apriori_struct(opts.case, dataRoot);
bD = model.anisotropy(d.R, d.k);
ok = d.k > 1e-6*max(d.k);          % b is undefined where there is no turbulence

C0 = model.constants();
Cd = C0;  Cd.blocking.p = evalc_val(@symderiv.solve_p_from_anchors);

variants = { ...
  'SSG (no blocking)',              false, C0 ; ...
  'SSG + phi_B, p = 2.0 (shipped)',  true, C0 ; ...
  'SSG + phi_B, p = 0.859 (RDT)',    true, Cd };

rows = {};
for i = 1:size(variants,1)
    o = struct('model','SSG', 'blocking',variants{i,2}, ...
               'relax',opts.relax, 'maxIter',opts.maxIter, ...
               'tol',opts.tol, 'constants',variants{i,3});
    [b, info] = apriori.solve_asm(d, o);
    Ct = apriori.correlation_Cij(b(ok,:), bD(ok,:));
    rows(end+1,:) = {variants{i,1}, Ct(1), Ct(2), Ct(3), Ct(4), Ct(5), Ct(6), ...
                     double(info.converged), info.residual}; %#ok<AGROW>
    fprintf(['%-32s C~b11 %6.3f  C~b22 %6.3f  C~b33 %6.3f  ' ...
             'C~b12 %6.3f  C~b13 %6.3f  C~b23 %6.3f   conv=%d (res %.1e)\n'], ...
        variants{i,1}, Ct(1), Ct(2), Ct(3), Ct(4), Ct(5), Ct(6), ...
        info.converged, info.residual);
    if ~info.converged
        warning('tabs:asmNotConverged', ...
          ['"%s" did not converge (res %.2e). Its correlations are indicative ' ...
           'only and must not be quoted as a result.'], ...
           variants{i,1}, info.residual);
    end
end

T = util.mkTable(rows, {'Variant','Cb11','Cb22','Cb33','Cb12','Cb13','Cb23', ...
                        'Converged','Residual'});
util.printf_table(T, fullfile('results','tables','T03_apriori.csv'));

fprintf(['\nBenchmark (Modesti 2020, two-basis eddy-viscosity fit, a priori ' ...
         'square duct):\n  C~b22 >= 0.911,  C~b23 >= 0.743\n']);
end

function v = evalc_val(f)
txt = evalc('v = f();'); %#ok<NASGU>
end
