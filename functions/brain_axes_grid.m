function [fig, ax, layout] = brain_axes_grid(n_rows, n_cols, col_labels, row_labels, fig_title, extra_bottom_px)
%BRAIN_AXES_GRID  Figure with a grid of equal-sized axes for brain plots.
%
%   [fig, ax, layout] = brain_axes_grid(n_rows, n_cols, col_labels, ...
%                                       row_labels, fig_title, extra_bottom_px)
%
% Column labels, row labels and the title are drawn as figure annotations
% rather than axes titles, so they don't shrink the axes and every brain
% is drawn at the same size.
%
% Inputs:
%   n_rows, n_cols  - grid size
%   col_labels      - cell array of n_cols strings (or {})
%   row_labels      - cell array of n_rows strings (or {})
%   fig_title       - string or cell array of lines (or '')
%   extra_bottom_px - empty space below the grid, in pixels, for other
%                     axes (default 0)
% Outputs:
%   fig    - figure handle
%   ax     - [n_rows x n_cols] axes handles
%   layout - struct of pixel sizes, to position extra axes:
%            .W, .H (figure), .left, .panel_w, .extra_bottom
%
% Written by Claude Code (Opus 5.5) 2026.

if nargin < 6; extra_bottom_px = 0; end

% Panel size matches the aspect of a lateral/medial view of a hemisphere
panel_w = 190;
panel_h = 130;
title_h = 30 * max(1, numel(cellstr(fig_title))) * ~isempty(fig_title);
label_h = 25 * ~isempty(col_labels);
left    = 70 * ~isempty(row_labels) + 10;
right   = 10;
bottom  = 10 + extra_bottom_px;
top     = 10 + title_h + label_h;

W = left + n_cols * panel_w + right;
H = top + n_rows * panel_h + bottom;
fig = figure('Color', 'w', 'Units', 'pixels', 'Position', [50 50 W H]);

ax = gobjects(n_rows, n_cols);
for r = 1:n_rows
    for c = 1:n_cols
        x = left + (c - 1) * panel_w;
        y = H - top - r * panel_h;
        ax(r, c) = axes(fig, 'Units', 'normalized', ...
            'Position', [x / W, y / H, panel_w / W, panel_h / H]);
    end
end

% Labels (normalized figure coordinates)
for c = 1:numel(col_labels)
    x = left + (c - 1) * panel_w;
    annotation(fig, 'textbox', [x / W, (H - top) / H, panel_w / W, label_h / H], ...
        'String', col_labels{c}, 'EdgeColor', 'none', 'FontSize', 11, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
end
for r = 1:numel(row_labels)
    y = H - top - r * panel_h;
    annotation(fig, 'textbox', [0, y / H, left / W, panel_h / H], ...
        'String', row_labels{r}, 'EdgeColor', 'none', 'FontSize', 11, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
end
if ~isempty(fig_title)
    annotation(fig, 'textbox', [0, (H - 10 - title_h) / H, 1, title_h / H], ...
        'String', fig_title, 'EdgeColor', 'none', 'FontSize', 13, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
end

layout = struct('W', W, 'H', H, 'left', left, 'panel_w', panel_w, ...
    'extra_bottom', extra_bottom_px);

end
