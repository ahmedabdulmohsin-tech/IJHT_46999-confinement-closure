function C = unpack_params(x, freeParams, C)
%UNPACK_PARAMS  Fitted parameter vector -> constants struct.
%
%   C = calib.unpack_params(x)                      % legacy: x = [CB; p; nExp]
%   C = calib.unpack_params(x, {'CB'})              % fit CB only
%   C = calib.unpack_params(x, {'CB','p'}, C0)
%
%   Anything not named in freeParams keeps its value from C (model.constants
%   by default). p is set by the two RDT anchors and nExp by consistency with
%   the EB-RSM blending function, so the default free set is CB alone -
%   fitting the other two would break the model's reduction to published
%   EB-RSM at a single wall, which is one of its verification properties.

if nargin < 2 || isempty(freeParams), freeParams = {'CB','p','nExp'}; end
if nargin < 3 || isempty(C),          C = model.constants();          end
if ischar(freeParams), freeParams = {freeParams}; end

assert(numel(x) == numel(freeParams), 'calib:sizeMismatch', ...
    'x has %d entries but %d free parameters were named.', ...
    numel(x), numel(freeParams));

for i = 1:numel(freeParams)
    switch freeParams{i}
        case 'CB',   C.blocking.CB   = x(i);
        case 'p',    C.blocking.p    = x(i);
        case 'nExp', C.blocking.nExp = x(i);
        otherwise
            error('calib:unknownParam', ...
                'Unknown calibration parameter "%s".', freeParams{i});
    end
end
end
