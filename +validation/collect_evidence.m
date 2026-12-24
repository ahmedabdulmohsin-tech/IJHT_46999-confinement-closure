function ev = collect_evidence()
%COLLECT_EVIDENCE  Gather whatever can honestly be measured right now.
%
%   Every field written here is a MEASUREMENT. If something cannot be
%   measured, this function leaves the field absent so that check_targets
%   reports BLOCKED. Do not add a field you did not compute.

ev = struct();

% ---- G0 ---------------------------------------------------------------
try
    % 'here' is matlab/+validation, so the suite is TWO levels up, at the
    % repository root: matlab/+validation/../../tests. With one '..' this
    % pointed at matlab/tests, which does not exist, so run_all_tests was never
    % found and G0 reported BLOCKED for a missing file rather than for a
    % missing test run.
    here = fileparts(mfilename('fullpath'));
    addpath(fullfile(here,'..','..','tests'));
    ok = evalc_bool(@run_all_tests);
    ev.G0_environment.unit_tests = ok;
catch ME
    fprintf('collect_evidence: unit tests errored: %s\n', ME.message);
end
% Only report a release when actually running MATLAB. Under Octave this
% criterion stays absent and is therefore BLOCKED, not FAIL - the harness
% must not claim to have measured something it cannot measure.
if isempty(ver('octave'))
    try
        ev.G0_environment.matlab_release = version('-release');
    catch
    end
else
    fprintf('collect_evidence: running under Octave; MATLAB release check is BLOCKED.\n');
end
try
    ev.G0_environment.base_constants_frozen = validation.check_constants_frozen();
catch
end

% ---- G1 ---------------------------------------------------------------
try
    p = evalc_val(@symderiv.solve_p_from_anchors);
    [~, rep] = evalc_rep(@() symderiv.check_corner_limit(p));
    ev.G1_theory_anchor.corner_amplification = rep.A2_predicted;
catch ME
    fprintf('collect_evidence: corner anchor not evaluable: %s\n', ME.message);
end
% singleWallVerified is deliberately NOT collected here - it is a HUMAN
% criterion and check_targets will mark it as such.

% ---- G2 ---------------------------------------------------------------
try
    T = evalc_table(@() dnsio.build_case_registry('data'));
    ev.G2_data.cases_on_disk = sum(T.OnDisk);
catch ME
    fprintf('collect_evidence: registry unavailable: %s\n', ME.message);
end

% ---- G3 ---------------------------------------------------------------
% Measurable with the 1-D solver, which is exactly what G3's 'how' field
% names ("solver1d2d.channel_rsm at Retau in {550,1000}"). Four solver runs;
% if any of them fails to converge, channel_errors errors out and these
% fields stay absent - a non-converged profile must not be scored.
try
    E = evalc_val(@validation.channel_errors);
    ev.G3_preservation_channel.eps2_U_vs_base  = E.eps2_U_vs_base;
    ev.G3_preservation_channel.eps2_R_vs_base  = E.eps2_R_vs_base;
    ev.G3_preservation_channel.eps2_U_absolute = E.eps2_U_absolute;
catch ME
    fprintf('collect_evidence: channel errors not evaluable: %s\n', ME.message);
end

% ---- G5 and G10 -------------------------------------------------------
% Measurable now that solver1d2d.duct_rsm exists. duct_errors only returns a
% field for a CONVERGED run, so a still-evolving duct solution leaves the
% criterion BLOCKED instead of contributing a number that depends on where
% the iteration stopped.
try
    Ed = evalc_val(@validation.duct_errors);
    if isfield(Ed,'Usmax_rel_error')
        ev.G5_secondary_flow.Usmax_rel_error = Ed.Usmax_rel_error;
    end
    if isfield(Ed,'eps2_b23')
        ev.G5_secondary_flow.eps2_b23 = Ed.eps2_b23;
    end
    if isfield(Ed,'clipping_events')
        ev.G10_realizability.clipping_events = Ed.clipping_events;
    end
catch ME
    fprintf('collect_evidence: duct errors not evaluable: %s\n', ME.message);
end

% G4, G6-G9 still require work that does not exist yet (a priori pipeline,
% calibration, the aspect-ratio sweep, thermal). Leaving those absent is
% correct.
end

function v = evalc_bool(f), txt = evalc('v = f();'); end %#ok<STOUT>
function v = evalc_val(f),  txt = evalc('v = f();'); end %#ok<STOUT>
function [a,b] = evalc_rep(f), txt = evalc('[a,b] = f();'); end %#ok<STOUT>
function T = evalc_table(f), txt = evalc('T = f();'); end %#ok<STOUT>
