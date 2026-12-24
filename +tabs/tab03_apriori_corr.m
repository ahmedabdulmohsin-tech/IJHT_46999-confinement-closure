function T = tab03_apriori_corr(results, labels)
%TAB03_APRIORI_CORR  Table T3: component-wise a priori correlations.
n = numel(results);
M = zeros(n,7);
for i = 1:n
    M(i,1:6) = results(i).Ctil_phi;
    M(i,7)   = results(i).err_phi;
end
T = [table(labels(:),'VariableNames',{'Model'}), ...
     array2table(M, 'VariableNames', {'C11','C22','C33','C12','C13','C23','eps2_b'})];
util.printf_table(T, fullfile('results','tables','T03_apriori_corr.csv'));
end
