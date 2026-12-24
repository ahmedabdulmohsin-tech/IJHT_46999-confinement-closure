function [II, III, lam] = invariants(b)
%INVARIANTS  Second and third invariants of b_ij and its sorted eigenvalues.
%   II  = -0.5 b_ij b_ji      (note the sign convention; some papers use +)
%   III =  1/3 b_ij b_jk b_ki
%   lam = [N x 3] eigenvalues sorted descending (lam1 >= lam2 >= lam3)
N   = size(b,1);
B   = util.voigt2full(b);
II  = zeros(N,1);  III = zeros(N,1);  lam = zeros(N,3);
for q = 1:N
    A = B(:,:,q);
    II(q)  = -0.5*trace(A*A);
    III(q) =  (1/3)*trace(A*A*A);
    e = sort(eig(0.5*(A+A.')), 'descend');
    lam(q,:) = e(:).';
end
end
