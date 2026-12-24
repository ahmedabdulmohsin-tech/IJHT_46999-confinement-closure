function s = style()
%STYLE  Single source of truth for figure styling.
s.fontSize   = 11;
s.lineWidth  = 1.4;
s.markerSize = 5;
s.width      = 16;    % cm, single column of a two-column paper is ~8.5
s.height     = 11;
s.colors     = [0 0 0; 0.85 0.33 0.10; 0 0.45 0.74; 0.47 0.67 0.19; 0.49 0.18 0.56];
s.styles     = {'-','--','-.',':','-'};
s.outdir     = fullfile('results','figures');
if ~exist(s.outdir,'dir'), mkdir(s.outdir); end
end

