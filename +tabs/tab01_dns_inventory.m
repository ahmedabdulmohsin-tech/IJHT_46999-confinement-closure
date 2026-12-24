function T = tab01_dns_inventory(dataRoot)
%TAB01_DNS_INVENTORY  Table T1: reference DNS cases, sources, licences.
if nargin < 1, dataRoot = 'data'; end
T = dnsio.build_case_registry(dataRoot);
util.printf_table(T, fullfile('results','tables','T01_dns_inventory.csv'));
end
