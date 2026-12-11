%% STEP 3: Eigenmode decomposition of the data in cfg.data_file
% Saves outputs/step3_mode_weights.mat and figures/step3_mode_timeseries.png
%
% Written by Lachlan HW Hamilton, QIMR Berghoger, 2026
% using Claude Code (Opus 5.5) to adapt original repository.

cfg = get_config();
load(cfg.eigenmode_file, 'eigenmodes');
load(cfg.data_file, 'data', 't');

% From a given dataset, calculate the mode weights
mode_weights = calc_eigendecomposition(double(data), eigenmodes);
save(cfg.weights_file, 'mode_weights', 't');

%% Figure: mode time-series (modes on y, time on x)
n = cfg.plot.n_mode_ts;
c_max = max(abs(mode_weights(1:n, :)), [], 'all');
fig = figure('Color', 'w', 'Position', [50 50 900 500]);
imagesc(t * 1e3, 1:n, mode_weights(1:n, :), [-c_max c_max]);
colormap(diverging_colormap());
cb = colorbar;
cb.Label.String = 'Mode weight';
set(gca, 'YTick', 1:n, 'FontSize', 9);
xlabel('Time (ms)');
ylabel('Mode');
exportgraphics(fig, fullfile(cfg.figure_dir, 'step3_mode_timeseries.png'), 'Resolution', 150);
