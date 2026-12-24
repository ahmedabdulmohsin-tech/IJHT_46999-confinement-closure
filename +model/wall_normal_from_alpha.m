function n = wall_normal_from_alpha(gradAlpha, tiny)
%WALL_NORMAL_FROM_ALPHA  Wall-normal-free blocking direction.
%
%   n = model.wall_normal_from_alpha(gradAlpha) returns the unit vector
%   n_i = dAlpha/dx_i / |dAlpha/dx| , where alpha is the elliptic-blending
%   scalar.
%
%   WHY THIS AND NOT A GEOMETRIC WALL NORMAL:
%   In a duct there is no single wall, so a precomputed wall-distance vector
%   is ambiguous exactly where the physics matters (the corner). Deriving the
%   direction from the gradient of a solved scalar makes the closure
%   wall-normal-free in the sense of Gerolymos & Vallet (2001, AIAA J.
%   39:1833-1842) while still supplying a direction for the blocking operator.
%
%   INPUT
%     gradAlpha : [N x 3] gradient of the blending scalar at N points
%     tiny      : (optional) floor on |gradAlpha|, default model.constants
%
%   OUTPUT
%     n         : [N x 3] unit vectors; zero rows where |gradAlpha| < tiny

if nargin < 2
    C = model.constants(); tiny = C.num.tiny;
end
validateattributes(gradAlpha, {'numeric'}, {'2d','ncols',3,'real','finite'});

mag = sqrt(sum(gradAlpha.^2, 2));
n   = zeros(size(gradAlpha));
ok  = mag > tiny;
n(ok,:) = gradAlpha(ok,:) ./ mag(ok);
end
