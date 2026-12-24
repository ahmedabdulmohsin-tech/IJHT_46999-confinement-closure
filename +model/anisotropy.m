function b = anisotropy(R, k, tiny)
%ANISOTROPY  Anisotropy tensor b_ij = R_ij/(2k) - d_ij/3.
if nargin < 3, C = model.constants(); tiny = C.num.tiny; end
kk = max(k, tiny);
b  = R ./ (2*kk);
b(:,1:3) = b(:,1:3) - 1/3;
end
