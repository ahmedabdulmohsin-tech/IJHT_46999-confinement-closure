function [x, meta] = pack_params(C, freeParams)
%PACK_PARAMS  Free calibration parameters -> vector.
%
%   [x, meta] = calib.pack_params()                 % CB only (default)
%   [x, meta] = calib.pack_params(C, {'CB','p'})
%
%   Only the blocking-term parameters are ever calibrated. Everything else in
%   model.constants is inherited from published work and must NOT be tuned -
%   re-tuning a base model's constants and then claiming the new term caused
%   the improvement is the classic way to make ablation A1 meaningless.
%
%   The default free set is CB ALONE, and that is a deliberate narrowing of
%   the original {CB, p, nExp}:
%     p    is fixed by the two RDT anchors, p = ln2/ln[(A2-1)/(A1-1)]. It is a
%          theoretical result, not a fitting parameter; calib.objective also
%          carries the corner anchor as a penalty for the same reason.
%     nExp is fixed at 3 by consistency with the EB-RSM blending function
%          (verified against the v2306 source, where Phi = (1-f^3)Phi^W +
%          f^3 Phi^H). At that value the closure reduces exactly to published
%          EB-RSM at a single wall, which is a verification property worth
%          more than the extra degree of freedom.
%   Fitting either of them would trade a theoretical constraint for a slightly
%   better fit, which is the opposite of what this model is for.

if nargin < 1 || isempty(C), C = model.constants(); end
if nargin < 2 || isempty(freeParams), freeParams = {'CB'}; end
if ischar(freeParams), freeParams = {freeParams}; end

allNames = {'CB','p','nExp'};
allVals  = [C.blocking.CB, C.blocking.p, C.blocking.nExp];
allLb    = [0.05, 0.3, 1.0];
allUb    = [15.0, 4.0, 6.0];

n = numel(freeParams);
x = zeros(n,1);  meta.lb = zeros(n,1);  meta.ub = zeros(n,1);
meta.names = freeParams;
for i = 1:n
    j = find(strcmp(allNames, freeParams{i}), 1);
    assert(~isempty(j), 'calib:unknownParam', ...
        'Unknown calibration parameter "%s".', freeParams{i});
    x(i)       = allVals(j);
    meta.lb(i) = allLb(j);
    meta.ub(i) = allUb(j);
end
meta.freeParams = freeParams;
end
