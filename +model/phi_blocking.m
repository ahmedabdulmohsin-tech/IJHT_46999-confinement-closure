function phiB = phi_blocking(R, eps, k, nWalls, weights, Lambda, C)
%PHI_BLOCKING  Confinement-aware multi-wall BLOCKING term phi_ij,B.
%
%   ============================ READ THIS ==============================
%   THIS IS A BLOCKING TERM. IT IS NOT A WALL-REFLECTION / ECHO TERM.
%
%   The classical Gibson & Launder (1978) wall-reflection term assumes the
%   surface contribution to the pressure fluctuation OPPOSES the volume
%   contribution. Two independent analyses show that is wrong:
%     - Manceau, Wang & Laurence (2001) J. Fluid Mech. 438:307-338
%       (method of images)
%     - Gerolymos, Senechal & Vallet (2013) J. Fluid Mech. 720:15-65
%       (exact Green's-function split of p' into volume and surface parts)
%   Both find the two parts are of the SAME sign and comparable magnitude
%   near the wall.
%
%   The physically defensible mechanism is kinematic blocking: the
%   impermeability condition suppresses the wall-normal fluctuation and
%   redistributes that energy into the wall-parallel components. That is
%   what this operator does, and its sign must never be flipped to "reflect".
%   ======================================================================
%
%   phiB = model.phi_blocking(R, eps, k, nWalls, weights, Lambda)
%
%   INPUT
%     R       : [N x 6] Reynolds stresses, Voigt order [11 22 33 12 13 23]
%     eps     : [N x 1] dissipation rate
%     k       : [N x 1] turbulent kinetic energy
%     nWalls  : [N x 3 x W] unit blocking directions, one per contributing wall
%     weights : [N x W] non-negative per-wall weights (typically the blocking
%               measures lam_w; they need not sum to one)
%     Lambda  : [N x 1] confinement parameter from model.lambda_confinement
%     C       : (optional) constants struct
%
%   OUTPUT
%     phiB    : [N x 6] traceless redistribution contribution
%
%   FORM
%     phi_ij,B = -C_B * Lambda * (eps/k) * sum_w weight_w *
%                [ R_ik n_j n_k + R_jk n_i n_k
%                  - 0.5 * R_kl n_k n_l * ( n_i n_j + delta_ij ) ]
%
%   The bracket is exactly traceless by construction:
%     trace = 2 R_nn - 0.5 R_nn (1 + 3) = 0.
%   This is verified by tests/test_traceless.m and must stay true for any
%   future modification.

if nargin < 7, C = model.constants(); end

N = size(R,1);
W = size(nWalls,3);
validateattributes(R,       {'numeric'}, {'2d','ncols',6,'real','finite'});
validateattributes(eps,     {'numeric'}, {'column','numel',N,'real','finite'});
validateattributes(k,       {'numeric'}, {'column','numel',N,'real','finite'});
validateattributes(weights, {'numeric'}, {'2d','nrows',N,'ncols',W,'nonnegative'});
validateattributes(Lambda,  {'numeric'}, {'column','numel',N,'real','finite'});

tiny  = C.num.tiny;
scale = C.blocking.CB .* Lambda .* eps ./ max(k, tiny);   % [N x 1]

phiB = zeros(N,6);
idx  = [1 4 5; 4 2 6; 5 6 3];    % Voigt -> full 3x3 index map

for w = 1:W
    n = nWalls(:,:,w);                       % [N x 3]
    ww = weights(:,w);                       % [N x 1]

    % R_kl n_k n_l
    Rnn = zeros(N,1);
    for a = 1:3
        for b = 1:3
            Rnn = Rnn + R(:,idx(a,b)) .* n(:,a) .* n(:,b);
        end
    end

    % R_ik n_k
    Rn = zeros(N,3);
    for a = 1:3
        for b = 1:3
            Rn(:,a) = Rn(:,a) + R(:,idx(a,b)) .* n(:,b);
        end
    end

    for a = 1:3
        for b = a:3
            dab  = double(a == b);
            term = Rn(:,a).*n(:,b) + Rn(:,b).*n(:,a) ...
                   - 0.5 .* Rnn .* ( n(:,a).*n(:,b) + dab );
            phiB(:, idx(a,b)) = phiB(:, idx(a,b)) - scale .* ww .* term;
        end
    end
end
end
