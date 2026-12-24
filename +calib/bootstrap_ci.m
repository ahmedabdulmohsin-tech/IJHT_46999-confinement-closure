function out = bootstrap_ci(cases, xHat, opts)
%BOOTSTRAP_CI  Non-parametric bootstrap confidence intervals on the constants.
%
%   The solver is deterministic, so there are no repeats in the ML sense.
%   Uncertainty comes from the calibration data. Resample the calibration
%   cases with replacement, refit, and report percentile intervals. These are
%   the intervals that go into Table T2 and Figure F12.

if nargin < 3, opts = struct(); end
if ~isfield(opts,'B'), opts.B = 200; end
rng(0);

nC = numel(cases);
X  = nan(opts.B, numel(xHat));
for b = 1:opts.B
    idx = randi(nC, nC, 1);
    try
        r = calib.run_calibration(cases(idx), setfield(opts,'nStarts',3)); %#ok<SFLD>
        X(b,:) = r.x(:).';
    catch ME
        warning('calib:bootFail','Bootstrap draw %d failed: %s', b, ME.message);
    end
end
X = X(all(isfinite(X),2), :);

out.samples = X;
out.mean    = mean(X,1);
out.ci95    = prctile(X, [2.5 97.5], 1);
out.nUsed   = size(X,1);
fprintf('bootstrap_ci: %d/%d successful draws\n', out.nUsed, opts.B);
end
