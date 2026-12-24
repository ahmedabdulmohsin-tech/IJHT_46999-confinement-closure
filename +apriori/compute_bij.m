function [b, k] = compute_bij(R)
%COMPUTE_BIJ  Anisotropy tensor and TKE from a Reynolds-stress field.
%   INPUT  R [N x 6] Voigt (11 22 33 12 13 23)
%   OUTPUT b [N x 6], k [N x 1]
k = 0.5*sum(R(:,1:3), 2);
b = model.anisotropy(R, k);
end
