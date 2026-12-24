function out = sobol_indices(qoiFun, lb, ub, N, names)
%SOBOL_INDICES  First-order and total Sobol' indices (Saltelli estimator).
%
%   MATLAB has NO built-in for this. Do not go looking for one. This is the
%   standard Saltelli (2010) scheme built on sobolset from the Statistics and
%   Machine Learning Toolbox.
%
%   qoiFun : function handle, accepts [M x d] and returns [M x 1]
%   N      : base sample size (total cost = N*(d+2) evaluations)

d = numel(lb);
if nargin < 5, names = arrayfun(@(i) sprintf('x%d',i), 1:d, 'uni', 0); end

p  = sobolset(2*d, 'Skip', 1e3, 'Leap', 1e2);
p  = scramble(p, 'MatousekAffineOwen');
Z  = net(p, N);
A  = lb(:).' + Z(:,1:d)    .* (ub(:).' - lb(:).');
B  = lb(:).' + Z(:,d+1:2*d).* (ub(:).' - lb(:).');

yA = qoiFun(A);  yB = qoiFun(B);
f0 = mean([yA; yB]);
VY = var([yA; yB], 1);

S1 = zeros(1,d);  ST = zeros(1,d);
for i = 1:d
    AB = A;  AB(:,i) = B(:,i);
    yAB = qoiFun(AB);
    S1(i) = mean(yB.*(yAB - yA)) / VY;
    ST(i) = mean((yA - yAB).^2) / (2*VY);
end

out.S1 = S1;  out.ST = ST;  out.names = names;
out.table = table(names(:), S1(:), ST(:), 'VariableNames', {'Parameter','S1','ST'});
out.cost  = N*(d+2);
disp(out.table);
end
