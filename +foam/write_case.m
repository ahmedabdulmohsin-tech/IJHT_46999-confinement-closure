function caseDir = write_case(templateDir, caseDir, subs)
%WRITE_CASE  Clone an OpenFOAM case template and substitute placeholders.
%   subs : struct, each field NAME replaces the token @NAME@ in every file.
assert(exist(templateDir,'dir')==7, 'foam:noTemplate','Missing %s', templateDir);
if exist(caseDir,'dir'), rmdir(caseDir,'s'); end
copyfile(templateDir, caseDir);

f = dir(fullfile(caseDir,'**','*'));
f = f(~[f.isdir]);
keys = fieldnames(subs);
for i = 1:numel(f)
    p = fullfile(f(i).folder, f(i).name);
    try, txt = fileread(p); catch, continue; end
    orig = txt;
    for j = 1:numel(keys)
        v = subs.(keys{j});
        if isnumeric(v), v = num2str(v, '%.10g'); end
        txt = strrep(txt, ['@' keys{j} '@'], v);
    end
    if ~strcmp(txt, orig)
        fid = fopen(p,'w'); fwrite(fid, txt); fclose(fid);
    end
end
left = 0;
for i = 1:numel(f)
    try, left = left + numel(regexp(fileread(fullfile(f(i).folder,f(i).name)),'@\w+@')); catch, end
end
assert(left==0, 'foam:unresolved', ...
   '%d unresolved @TOKEN@ placeholders remain in %s.', left, caseDir);
end
