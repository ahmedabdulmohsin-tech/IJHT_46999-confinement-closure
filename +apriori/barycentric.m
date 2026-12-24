function [xc, yc, C] = barycentric(b)
%BARYCENTRIC  Barycentric map coordinates of the anisotropy tensor.
%   [Banerjee, Krahl, Durst & Zenger 2007, J. Turbulence 8:N32]
%
%   C1c = lam1 - lam2          (one-component)
%   C2c = 2(lam2 - lam3)       (two-component)
%   C3c = 3 lam3 + 1           (three-component / isotropic)
%
%   Corner placement: 1C = (1,0), 2C = (0,0), 3C = (0.5, sqrt(3)/2)
[~,~,lam] = apriori.invariants(b);
C1 = lam(:,1) - lam(:,2);
C2 = 2*(lam(:,2) - lam(:,3));
C3 = 3*lam(:,3) + 1;
C  = [C1 C2 C3];
xc = C1*1.0 + C2*0.0 + C3*0.5;
yc = C1*0.0 + C2*0.0 + C3*(sqrt(3)/2);
end
