function T = build_case_registry(dataRoot)
%BUILD_CASE_REGISTRY  Inventory of reference DNS cases -> Table T1.
%
%   Every entry carries its DOI/URL and a licence field that is deliberately
%   set to 'VERIFY' where the licence was not confirmed. Do not change a
%   'VERIFY' to anything else without opening the record page.

if nargin < 1, dataRoot = fullfile('data'); end

% Retau of the AR sweep: the KTH DuctData page
% (https://www.mech.kth.se/~rvinuesa/DuctData/, accessed 2026-07-30) publishes
% AR = 5, 7, 10, 14.4 at Retau = 180 ONLY; AR = 1 and 3 exist at both 180 and
% 360 (both are on disk). The cross-AR sweep therefore runs at the matched
% Retau = 180 set, and the registry rows below state 180, not the 360 the
% planning draft assumed.
%
% SDT_Re2000 licence: CC BY 4.0 confirmed from the 4TU record metadata for
% DOI 10.4121/19221657.v2 (license field "CC BY 4.0", record opened 2026-07-30).
% AHP5000 remains VERIFY: dataset not obtained (author request required).
C = { ...
 % id            geometry        AR    Retau   Reb     Pr     source                                  licence
 'LM550',       'channel',       NaN,  550,    NaN,    NaN,  'Lee & Moser 2015 JFM 774:395',          'cite';
 'LM1000',      'channel',       NaN,  1000,   NaN,    NaN,  'Lee & Moser 2015 JFM 774:395',          'cite';
 'LM5200',      'channel',       NaN,  5200,   NaN,    NaN,  'Lee & Moser 2015 JFM 774:395',          'cite';
 'AHP5000',     'channelTherm',  NaN,  5000,   NaN,    0.71, 'Alcantara-Avila+ 2021 JFM 916',         'VERIFY';
 'SD_Re1000',   'squareDuct',    1,    1000,   NaN,    NaN,  'Pirozzoli+ 2018 JFM 840:631',           'cite';
 'SDT_Re2000',  'squareDuctTh',  1,    2000,   NaN,    1.00, 'Modesti & Pirozzoli 2022, 4TU 19221657','CC BY 4.0';
 'AR1',         'rectDuct',      1,    180,    NaN,    NaN,  'Vinuesa+ 2018 PRF 3:054606',            'cite';
 'AR3',         'rectDuct',      3,    180,    NaN,    NaN,  'Vinuesa+ 2018 PRF 3:054606',            'cite';
 'AR5',         'rectDuct',      5,    180,    NaN,    NaN,  'Vinuesa+ 2018 PRF 3:054606',            'cite';
 'AR7',         'rectDuct',      7,    180,    NaN,    NaN,  'Vinuesa+ 2018 PRF 3:054606',            'cite';
 'AR10',        'rectDuct',      10,   180,    NaN,    NaN,  'Vinuesa+ 2018 PRF 3:054606',            'cite';
 'AR14',        'rectDuct',      14.4, 180,    NaN,    NaN,  'Vinuesa+ 2018 PRF 3:054606',            'cite';
 'MCK_SD',      'squareDuct',    1,    NaN,    3500,   NaN,  'McConkey+ 2021 Sci Data 8:255',         'CC BY 4.0'};

T = util.mkTable(C, ...
   {'CaseID','Geometry','AR','Retau','Reb','Pr','Source','Licence'});

% mark which files are actually present on disk
nRows = util.tblHeight(T);
present = false(nRows,1);
for i = 1:nRows
    f = fullfile(dataRoot, util.tblGet(T,'CaseID',i));
    present(i) = exist(f,'dir') || exist([f '.dat'],'file') || exist([f '.csv'],'file');
end
T.OnDisk = present;

nMissing = sum(~present);
if nMissing > 0
    warning('dnsio:missingData', ...
      ['%d of %d reference cases are not on disk. Run data/download_datasets.sh, ' ...
       'and note that two of them require contacting the authors.'], nMissing, nRows);
end
end
