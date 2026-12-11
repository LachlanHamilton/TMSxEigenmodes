function cmap = diverging_colormap(n)
%DIVERGING_COLORMAP  Blue-white-red colormap for signed data.
%
%   cmap = diverging_colormap(n)
%
% Negative values are blue, zero is white, positive values are red.
% Replaces cbrewer('div','RdBu',...) so that no external package is needed.
%
% Written by Claude Code (Opus 5.5).

if nargin < 1; n = 256; end

% ColorBrewer RdBu anchor colours, from negative (blue) to positive (red)
anchors = [  5  48  97
            33 102 172
            67 147 195
           146 197 222
           209 229 240
           247 247 247
           253 219 199
           244 165 130
           214  96  77
           178  24  43
           103   0  31 ] / 255;

x = linspace(0, 1, size(anchors, 1));
cmap = interp1(x, anchors, linspace(0, 1, n));

end
