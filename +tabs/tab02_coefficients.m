function T = tab02_coefficients(calibOut, bootOut)
%TAB02_COEFFICIENTS  Table T2: model constants, analytical vs calibrated.
C = model.constants();
[~, meta] = calib.pack_params(C);

analytical = [NaN; symderiv.solve_p_from_anchors(); NaN];   % only p has an anchor
if nargin > 0 && ~isempty(calibOut), fitted = calibOut.x(:); else, fitted = [C.blocking.CB; C.blocking.p; C.blocking.nExp]; end
if nargin > 1 && ~isempty(bootOut)
    ciLo = bootOut.ci95(1,:).';  ciHi = bootOut.ci95(2,:).';
else
    ciLo = nan(3,1);  ciHi = nan(3,1);
end

T = table(meta.names(:), analytical, fitted, ciLo, ciHi, ...
    repmat({'square duct AR=1'},3,1), ...
    'VariableNames', {'Coefficient','Analytical_RDT','Calibrated','CI95_lo','CI95_hi','CalibrationCase'});
util.printf_table(T, fullfile('results','tables','T02_coefficients.csv'));
end
