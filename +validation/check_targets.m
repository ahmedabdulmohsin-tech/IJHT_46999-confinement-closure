function [allPass, report] = check_targets(spec, evidence)
%CHECK_TARGETS  Evaluate the acceptance specification and emit a status report.
%
%   [ok, report] = validation.check_targets()
%   [ok, report] = validation.check_targets('validation/targets.json', evidence)
%
%   PURPOSE
%   This function is what makes an autonomous "iterate until the results are
%   right" loop safe. The acceptance criteria live in a JSON file, not in the
%   agent's judgement, and every criterion resolves to exactly one of:
%
%       PASS     - measured and satisfied
%       FAIL     - measured and not satisfied
%       BLOCKED  - could not be measured (missing data, unfinished work package)
%       HUMAN    - requires a human decision the agent must not make
%       REPORT   - measured, reported, never a pass/fail condition
%
%   BLOCKED IS NOT PASS. A run in which every gate is BLOCKED has achieved
%   nothing and must not be described as success.
%
%   'evidence' is a struct whose fields are named after criteria and hold the
%   measured values, e.g. evidence.G5_secondary_flow.Usmax_rel_error = 0.12.
%   Criteria with no matching evidence field are BLOCKED, never assumed.

if nargin < 1 || isempty(spec), spec = fullfile('validation','targets.json'); end
if nargin < 2, evidence = struct(); end

assert(exist(spec,'file')==2, 'validation:noSpec', 'Missing spec file %s', spec);
S = jsondecode(fileread(spec));

rows = {};
counts = struct('PASS',0,'FAIL',0,'BLOCKED',0,'HUMAN',0,'REPORT',0);

for g = 1:numel(S.gates)
    G = S.gates(g);
    if iscell(G), G = G{1}; end
    gid = G.id;
    crits = G.criteria;
    for c = 1:numel(crits)
        K = crits(c);
        if iscell(K), K = K{1}; end
        [status, measured, detail] = local_eval(gid, K, evidence);
        counts.(status) = counts.(status) + 1;
        rows(end+1,:) = {gid, K.name, status, measured, detail}; %#ok<AGROW>
    end
end

report = util.mkTable(rows, {'Gate','Criterion','Status','Measured','Detail'});

% ---- summary -----------------------------------------------------------
fprintf('\n================ ACCEPTANCE REPORT ================\n');
for i = 1:util.tblHeight(report)
    mark = '   ';
    switch util.tblGet(report,'Status',i)
        case 'PASS',    mark = ' OK ';
        case 'FAIL',    mark = 'FAIL';
        case 'BLOCKED', mark = 'BLKD';
        case 'HUMAN',   mark = 'HUMN';
        case 'REPORT',  mark = 'RPT ';
    end
    fprintf('[%s] %-22s %-30s %s\n', mark, util.tblGet(report,'Gate',i), ...
        util.tblGet(report,'Criterion',i), util.tblGet(report,'Detail',i));
end
fprintf('---------------------------------------------------\n');
fprintf('PASS %d | FAIL %d | BLOCKED %d | HUMAN %d | REPORT %d\n', ...
    counts.PASS, counts.FAIL, counts.BLOCKED, counts.HUMAN, counts.REPORT);

allPass = (counts.FAIL == 0) && (counts.BLOCKED == 0) && (counts.HUMAN == 0) ...
          && (counts.PASS > 0);

if allPass
    fprintf('RESULT: all measurable criteria satisfied.\n');
else
    fprintf('RESULT: NOT COMPLETE.\n');
    if counts.BLOCKED > 0
        fprintf('  %d criteria are BLOCKED. That is not a pass. Do the work package.\n', counts.BLOCKED);
    end
    if counts.HUMAN > 0
        fprintf('  %d criteria need a human. Stop and ask.\n', counts.HUMAN);
    end
end
fprintf('===================================================\n\n');

util.writeTable(report, fullfile('results','tables','acceptance_report.csv'));
end

% =========================================================================
function [status, measured, detail] = local_eval(gid, K, ev)
measured = NaN;  detail = '';

% human-only criteria are never evaluable by the agent
if isfield(K,'note') && util.strContains(K.note, 'human')
    status = 'HUMAN';
    detail = 'requires a human decision';
    return
end
if strcmpi(K.type, 'reportOnly')
    status = 'REPORT';
    detail = 'measured and reported; not a pass/fail condition';
    if isfield(ev, gid) && isfield(ev.(gid), K.name)
        measured = ev.(gid).(K.name);
        detail   = sprintf('value = %s', num2str(measured));
    end
    return
end

if ~isfield(ev, gid) || ~isfield(ev.(gid), K.name)
    status = 'BLOCKED';
    detail = 'no evidence supplied';
    return
end
measured = ev.(gid).(K.name);

switch K.type
    case 'boolean'
        ok = isequal(logical(measured), logical(K.expect));
        detail = sprintf('%d (expect %d)', measured, K.expect);
    case 'equals'
        ok = isequal(measured, K.expect);
        detail = sprintf('%s (expect %s)', num2str(measured), num2str(K.expect));
    case 'atMost'
        ok = measured <= K.expect;
        detail = sprintf('%.4g <= %.4g', measured, K.expect);
    case 'atLeast'
        if ischar(K.expect)      % release strings
            ok = local_release_ge(measured, K.expect);
            detail = sprintf('%s >= %s', measured, K.expect);
        else
            ok = measured >= K.expect;
            detail = sprintf('%.4g >= %.4g', measured, K.expect);
        end
    case 'atLeastCount'
        ok = measured >= K.expect;
        detail = sprintf('%d found (need %d)', measured, K.expect);
    case 'absTol'
        ok = abs(measured - K.expect) <= K.tol;
        detail = sprintf('%.4f vs %.4f (tol %.3f)', measured, K.expect, K.tol);
    case 'relativeNotWorseThan'
        % measured = (new - base)/base ; negative is an improvement
        ok = measured <= K.expect;
        detail = sprintf('%+.2f%% vs baseline (allowed +%.0f%%)', 100*measured, 100*K.expect);
    case 'improvesOverBaseline'
        ok = logical(measured);
        detail = sprintf('improves = %d', measured);
    case 'exceedsGridUncertainty'
        ok = logical(measured);
        detail = sprintf('exceeds GCI = %d', measured);
    otherwise
        status = 'BLOCKED';
        detail = sprintf('unknown criterion type "%s"', K.type);
        return
end

if ok, status = 'PASS'; else, status = 'FAIL'; end
end

function ok = local_release_ge(have, need)
h = local_relnum(have);  n = local_relnum(need);
ok = h >= n;
end

function v = local_relnum(r)
t = regexp(r, 'R?(\d{4})([ab])', 'tokens', 'once');
if isempty(t), v = 0; return; end
v = str2double(t{1})*2 + double(lower(t{2})=='b');
end
