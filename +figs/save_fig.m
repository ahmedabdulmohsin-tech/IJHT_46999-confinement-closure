function save_fig(h, name)
%SAVE_FIG  Export a figure as PDF and PNG. exportgraphics requires R2020a+.
s = figs.style();
set(h, 'Units','centimeters', 'Position',[2 2 s.width s.height], ...
       'PaperPositionMode','auto', 'Color','w');
exportgraphics(h, fullfile(s.outdir, [name '.pdf']), 'ContentType','vector');
exportgraphics(h, fullfile(s.outdir, [name '.png']), 'Resolution', 300);
fprintf('  wrote %s.{pdf,png}\n', fullfile(s.outdir, name));
end
