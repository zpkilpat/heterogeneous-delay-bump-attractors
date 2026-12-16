function yOut = panel_letter(fig, ax, s, dispPt, incFrac, dy, dx, yOver)
% PANEL_LETTER  Place a serif panel letter at the top left of an axes (including its labels and title).
%  dispPt  size in points as it appears in the printed figure; incFrac  width of the figure in the
%  paper as a fraction of the 540 pt text width. The MATLAB font size is scaled by the canvas width
%  (exportgraphics writes a page of about 0.753 pixels per point)
%  so that every figure shows the same letter size.
if nargin < 6, dy = 0; end
if nargin < 7, dx = 0; end
if nargin < 8, yOver = []; end
drawnow;
W = fig.Position(3);  H = fig.Position(4);
fs = dispPt*0.753*W/(540*incFrac);
if isnumeric(ax)          % explicit top-left corner in figure units
    x = ax(1);  yTop = ax(2);
else
    u = ax.Units;  ax.Units = 'pixels';  ti = ax.TightInset;  ax.Units = u;
    p = getpixelposition(ax, true);
    x = (p(1) - ti(1))/W;  yTop = min((p(2) + p(4) + ti(4))/H, 0.995);
end
yTop = yTop + dy;  x = x + dx;  h = 1.5*fs/H;
if ~isempty(yOver), yTop = yOver; end
yOut = yTop;
annotation(fig, 'textbox', [max(x, 0.002), yTop - h, 0.08, h], 'String', s, 'FontSize', fs, 'FontName', 'Times', ...
    'EdgeColor', 'none', 'VerticalAlignment', 'top', 'HorizontalAlignment', 'left', 'Margin', 0);
end
