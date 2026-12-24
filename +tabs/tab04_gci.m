function T = tab04_gci(caseName, N, phi, r, Fs)
%TAB04_GCI  Table T4: Roache grid-convergence index.
%   N   : [3 x 1] cell counts, coarse -> fine
%   phi : [3 x 1] the quantity of interest on each grid
%   r   : refinement ratio (default from N assuming 3-D)
%   Fs  : safety factor (1.25 for three grids)
if nargin < 4 || isempty(r),  r  = (N(3)/N(2))^(1/3); end
if nargin < 5 || isempty(Fs), Fs = 1.25; end

e21 = (phi(2)-phi(1));  e32 = (phi(3)-phi(2));
p   = log(abs(e21/e32))/log(r);
ea  = abs(e32/phi(3));
GCI = Fs*ea/(r^p - 1);

T = table({caseName}, N(:).', phi(:).', r, p, 100*GCI, ...
  'VariableNames', {'Case','Ncells','QoI','r','order_p','GCI_fine_pct'});
util.printf_table(T, fullfile('results','tables','T04_gci.csv'));

if p < 0.5 || p > 4
    warning('tabs:badOrder', ...
      ['Observed order of convergence p = %.2f is outside [0.5, 4]. The grids ' ...
       'are probably not in the asymptotic range; the GCI is not meaningful.'], p);
end
end
