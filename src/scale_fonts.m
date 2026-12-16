function scale_fonts(fig, titleFS, incFrac, dispTitlePt)
% SCALE_FONTS  Rescale every font in a figure so that panel titles of nominal size titleFS print at
%  dispTitlePt points (default 9) when the exported PDF is included at incFrac of the 540 pt text width.
%  exportgraphics writes a page of about 0.753 pixels per point, so fonts keep their nominal size on a
%  page that is later scaled to the text width.
if nargin < 4, dispTitlePt = 9; end
drawnow;
W = fig.Position(3);
k = dispTitlePt*0.753*W/(540*incFrac*titleFS);
h = findall(fig, '-property', 'FontSize');
old = arrayfun(@(x) x.FontSize, h);
isTxt = arrayfun(@(x) isa(x, 'matlab.graphics.primitive.Text'), h);
for i = find(~isTxt)'          % axes, legends and colorbars first, since they reset their own labels
    try, h(i).FontSize = old(i)*k; catch, end
end
for i = find(isTxt)'           % then every text object from its own original size
    try, h(i).FontSize = old(i)*k; catch, end
end
end
