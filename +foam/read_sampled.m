function D = read_sampled(caseDir, funcName, timeName)
%READ_SAMPLED  Read OpenFOAM postProcess 'raw' output into MATLAB.
%
%   WHY NOT VTK: MathWorks states that importing VTK files is not available
%   in native MATLAB or the Image Processing Toolbox. Rather than take a
%   File Exchange dependency, this pipeline configures OpenFOAM to write raw
%   ASCII columns via a sampling function object, which readmatrix ingests
%   directly. Zero dependencies, fully reproducible - fallback (1) in the plan.
%
%   Configure the case with, in system/<funcName>:
%       type surfaces; setFormat raw;   (or: type sets; setFormat raw;)

d = fullfile(caseDir, 'postProcessing', funcName);
assert(exist(d,'dir')==7, 'foam:noPostProc', ...
  ['No postProcessing/%s in %s. Did the function object run, and is ' ...
   'setFormat set to raw?'], funcName, caseDir);

if nargin < 3 || isempty(timeName)
    t = dir(d); t = t([t.isdir] & ~startsWith({t.name},'.'));
    tv = str2double({t.name});
    [~,i] = max(tv);
    timeName = t(i).name;
end

files = dir(fullfile(d, timeName, '*.xy'));
if isempty(files), files = dir(fullfile(d, timeName, '*.raw')); end
assert(~isempty(files), 'foam:noSamples','No .xy/.raw files in %s', fullfile(d,timeName));

D = struct('time', str2double(timeName), 'fields', struct());
for i = 1:numel(files)
    p  = fullfile(files(i).folder, files(i).name);
    A  = readmatrix(p, 'FileType','text', 'CommentStyle','#');
    [~,base] = fileparts(files(i).name);
    D.fields.(matlab.lang.makeValidName(base)) = A;
end
fprintf('read_sampled: %s @ t=%s -> %d field files\n', funcName, timeName, numel(files));
end
