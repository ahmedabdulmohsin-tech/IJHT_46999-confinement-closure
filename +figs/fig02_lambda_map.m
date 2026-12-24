function h = fig02_lambda_map(C)
%FIG02_LAMBDA_MAP  Lambda over the two normalised wall distances (F2).
%   Marks the corner value against the Nagata et al. (2010) anchor.
if nargin < 1, C = model.constants(); end
s = figs.style();

n  = 200;
a1 = linspace(0,1,n);  a2 = linspace(0,1,n);
[A1,A2] = meshgrid(a1,a2);

lam1 = model.blocking_measure(A1(:), C);
lam2 = model.blocking_measure(A2(:), C);
Lam  = reshape(model.lambda_confinement([lam1 lam2], C), n, n);

h = figure;
contourf(A1, A2, Lam, 20, 'LineColor','none'); hold on
[cc,hh] = contour(A1, A2, Lam, [0.5 1 1.5 2], 'k', 'LineWidth', 1);
clabel(cc, hh, 'FontSize', 9);
plot(0, 0, 'wp', 'MarkerSize', 12, 'MarkerFaceColor','r');
text(0.03, 0.06, sprintf('corner: \\Lambda = %.3f', ...
     model.lambda_confinement([1 1], C)), 'Color','w','FontSize',s.fontSize);
colorbar; axis square
xlabel('\alpha_1  (blending scalar, wall 1)','FontSize',s.fontSize);
ylabel('\alpha_2  (blending scalar, wall 2)','FontSize',s.fontSize);
title(sprintf('\\Lambda,  p = %.3f,  n = %g', C.blocking.p, C.blocking.nExp));
set(gca,'FontSize',s.fontSize);
figs.save_fig(h, 'F02_lambda_map');
end
