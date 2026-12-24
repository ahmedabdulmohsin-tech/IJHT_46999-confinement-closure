function [ok, changed] = check_constants_frozen()
%CHECK_CONSTANTS_FROZEN  Guard against silently re-tuning the base model.
%
%   Only CB, p and nExp are calibratable. Everything else in model.constants
%   comes from published work. Re-tuning a base model's constants and then
%   attributing the improvement to the new term is how ablation A1 becomes
%   meaningless, and it is the easiest thing for an optimisation loop to do
%   by accident.
%
%   This function is called by G0 and should be called again before any
%   result is written.

C = model.constants();

frozen = { ...
 'LRR.C1',    1.8;   'LRR.C2',   0.6;
 'SSG.C1',    3.4;   'SSG.C1s',  1.8;  'SSG.C2', 4.2;
 'SSG.C3',    0.8;   'SSG.C3s',  1.3;  'SSG.C4', 1.25; 'SSG.C5', 0.4;
 'eps.Ce1',   1.44;  'eps.Ce2',  1.83; 'eps.sigma', 1.0;
 % eps.CL and eps.Ceta were 0.164 / 75.0 here until they were found to be the
 % Durbin v2-f elliptic-RELAXATION constants rather than the EB-RSM
 % elliptic-BLENDING ones. Manceau (2015) IJHFF 51:195-220 Eq. C.13 gives
 % 0.133 / 80, which is also what OpenFOAM v2306 EBRSM.C ships. This is a
 % correction to the published source, evidenced by a direct comparison
 % against that reference implementation on the Re_tau = 1000 duct - not a
 % re-tuning, which is what the rest of this list exists to prevent.
 'eps.Cmu',   0.22;  'eps.Ct',   6.0;  'eps.CL', 0.133; 'eps.Ceta', 80.0;
 'thermal.cTheta', 0.22; 'thermal.Prt', 0.85;
 'anchor.cornerAmplification', 2.121};

changed = {};
for i = 1:size(frozen,1)
    parts = strsplit(frozen{i,1}, '.');
    v = C.(parts{1}).(parts{2});
    if abs(v - frozen{i,2}) > 1e-12
        changed{end+1,1} = sprintf('%s: %g -> %g', frozen{i,1}, frozen{i,2}, v); %#ok<AGROW>
    end
end

ok = isempty(changed);
if ~ok
    fprintf('check_constants_frozen: %d FROZEN CONSTANT(S) MODIFIED\n', numel(changed));
    fprintf('  %s\n', changed{:});
    fprintf(['  These are published values, not free parameters. If a change is\n' ...
             '  genuinely justified, say so explicitly in the manuscript and in\n' ...
             '  the commit message - do not let it ride.\n']);
else
    fprintf('check_constants_frozen: OK, base model constants untouched.\n');
end
end
