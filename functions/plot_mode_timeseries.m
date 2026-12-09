function fig = plot_mode_timeseries(mode_weights, t_ms, n_plot, fig_title)
%PLOT_MODE_TIMESERIES  Image of mode weights: modes on y, time on x.
%
%   fig = plot_mode_timeseries(mode_weights, t_ms, n_plot, fig_title)
%
% Inputs:
%   mode_weights - [N x T] mode time-series a_mu(t)
%   t_ms         - [1 x T] time [ms]
%   n_plot       - number of modes to show (the first n_plot)
%   fig_title    - title string
%
% Lachlan HW Hamilton, QIMRB 2024

W = mode_weights(1:n_plot, :);
c_max = max(abs(W(:)));

fig = figure('Color', 'w', 'Position', [50 50 900 500]);
imagesc(t_ms, 1:n_plot, W);
colormap(gca, diverging_colormap());
set(gca, 'CLim', [-c_max, c_max], 'YDir', 'reverse', 'YTick', 1:n_plot, 'FontSize', 9);
cb = colorbar;
cb.Label.String = 'Mode weight a_\mu(t)';
xlabel('Time (ms)');
ylabel('Mode \mu');
title(fig_title);

end
