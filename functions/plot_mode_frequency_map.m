function fig = plot_mode_frequency_map(omp_result, freqs_hz, fig_title)
%PLOT_MODE_FREQUENCY_MAP  Selected OMP atoms on a mode x frequency grid.
%
%   fig = plot_mode_frequency_map(omp_result, freqs_hz, fig_title)
%
% Each cell is one mode-frequency atom, coloured by |weight| on a log
% scale (weights span orders of magnitude across modes). Unselected atoms
% are white.
%
% Lachlan HW Hamilton, QIMRB 2024

w = omp_result.weight_matrix;
n_modes = size(w, 1);
log_w = log10(w);
log_w(w == 0) = NaN;
c_lim = max(log_w(:)) + [-3 0];          % show three orders of magnitude

fig = figure('Color', 'w', 'Position', [50 50 560 600]);
h = imagesc(freqs_hz, 1:n_modes, log_w, c_lim);
set(h, 'AlphaData', ~isnan(log_w));      % unselected atoms are blank
cmap = diverging_colormap(512);
colormap(gca, cmap(257:end, :));         % white -> red
cb = colorbar;
cb.Label.String = '|Atom weight| (log_{10})';

df = median(diff(freqs_hz));
set(gca, 'YDir', 'reverse', 'TickDir', 'out', 'Box', 'off', 'FontSize', 10, ...
    'XTick', freqs_hz(1):2*df:freqs_hz(end), 'Layer', 'top');
xlabel('Frequency (Hz)');
ylabel('Mode \mu');
title(fig_title, 'FontWeight', 'normal');

end
