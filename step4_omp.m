%% STEP 4: OMP of the mode time-series (as in run_omp_parallel.m)
% Saves outputs/step4_omp.mat and figures/step4_omp_atoms.png,
% figures/step4_omp_map.png, figures/step4_omp_dispersion.png
%
% Written by Lachlan HW Hamilton, QIMR Berghoger, 2026
% using Claude Code (Opus 5.5) to adapt original repository.

cfg = get_config();
opt = cfg.omp;
load(cfg.eigenmode_file, 'eigenmodes', 'eigenvalues', 'mesh');
load(cfg.weights_file, 'mode_weights', 't');

% OMP window for each time-step
dt = t(2) - t(1);
i0 = find(t >= opt.t_start, 1);
mode_ts = mode_weights(1:opt.n_modes, i0:(i0 + opt.n_time - 1));
t_ms = (0:opt.n_time-1) * dt * 1e3;

% Perform OMP on the mode time-series
[~, order, unexplained, weights, ~, Dict] = spacetime_decomp_omp_input_freqs( ...
    mode_ts, eye(opt.n_modes), opt.n_atoms, opt.freqs, opt.decay);
fprintf('OMP: %.1f%% unexplained after %d atoms\n', unexplained(end), opt.n_atoms);

% Mode and frequency of each selected atom (dictionary: frequency outer
% loop, mode inner loop)
atom_mode = mod(order - 1, opt.n_modes) + 1;
atom_freq = floor((order - 1) / opt.n_modes) + 1;
freqs_hz = opt.freqs / (opt.n_time * dt);
weight_matrix = zeros(opt.n_modes, numel(opt.freqs));
weight_matrix(sub2ind(size(weight_matrix), atom_mode, atom_freq)) = abs(weights);

save(cfg.omp_file, 'order', 'weights', 'unexplained', 'atom_mode', 'atom_freq', ...
    'freqs_hz', 'weight_matrix', 'mode_ts', 't_ms');

%% Figure 1: illustration of the first atoms, with their time course against the mode's
n = cfg.plot.n_atoms;
labels = compose('Mode %d, %g Hz', atom_mode(1:n), freqs_hz(atom_freq(1:n)).');
line_h = 170; % px below the brains for the time courses
[fig, ax, lay] = brain_axes_grid(2, n, labels, {'Lateral', 'Medial'}, '', line_h);
for k = 1:n
    mu = atom_mode(k);
    axes(ax(1, k)); plot_brain_surface(mesh, eigenmodes(:, mu), 'lateral'); %#ok<LAXES>
    axes(ax(2, k)); plot_brain_surface(mesh, eigenmodes(:, mu), 'medial');  %#ok<LAXES>

    atom_fit = reshape(double(2 * real(Dict(:, order(k)) * weights(k))), opt.n_time, opt.n_modes);
    x = lay.left + (k - 1) * lay.panel_w;
    axes(fig, 'Units', 'normalized', 'Position', ...
        [(x + 35) / lay.W, 45 / lay.H, (lay.panel_w - 45) / lay.W, (line_h - 60) / lay.H]);
    plot(t_ms, mode_ts(mu, :), 'Color', [0.6 0.6 0.6], 'LineWidth', 1.5);
    hold on
    plot(t_ms, atom_fit(:, mu), 'Color', [0.70 0.09 0.17], 'LineWidth', 1.2);
    xlim(t_ms([1 end]));
    xlabel('Time (ms)');
    if k == 1
        legend({'Mode', 'Atom'}, 'Location', 'best', 'Box', 'off', 'FontSize', 8);
    end
    set(gca, 'FontSize', 9, 'Box', 'off');
end
exportgraphics(fig, fullfile(cfg.figure_dir, 'step4_omp_atoms.png'), 'Resolution', 150);

%% Figure 2: atom weights for the first modes and frequencies
n_m = cfg.plot.map_modes;
f_keep = freqs_hz <= cfg.plot.map_max_hz;
fig = figure('Color', 'w', 'Position', [50 50 560 420]);
imagesc(freqs_hz(f_keep), 1:n_m, weight_matrix(1:n_m, f_keep));
cmap = diverging_colormap(512);
colormap(cmap(257:end, :)); % white -> red; white = not selected
cb = colorbar;
cb.Label.String = '|Atom weight|';
set(gca, 'YTick', 1:n_m, 'XTick', freqs_hz(f_keep), 'TickDir', 'out', 'Box', 'off');
xlabel('Frequency (Hz)');
ylabel('Mode');
exportgraphics(fig, fullfile(cfg.figure_dir, 'step4_omp_map.png'), 'Resolution', 150);

%% Figure 3: dispersion relation, atoms against the model's resonance
% Background: model transfer function |A(w,k)| (cortex_model_w_thalamus.m),
% normalised at each wavenumber k. Atoms: colour = weight relative to the
% strongest atom of the same mode.
p = cfg.param;
k_modes = sqrt(eigenvalues(1:opt.n_modes) * 1e6); % [m^-1]
k_grid = linspace(0, 1.05 * max(k_modes), 300);
f_grid = linspace(0, max(freqs_hz) + 4, 300).';
w = 2*pi * f_grid;
A = abs(p.gamma_s^2 ./ (-w.^2 - 1i*2*p.gamma_s*w + p.gamma_s^2 ...
    + p.rs^2 * p.gamma_s^2 * k_grid.^2 - p.gamma_s^2 * p.G * exp(1i*w*p.Tau)));
A = 0.99 * A ./ max(A, [], 1); % < 1, to stay in the grey part of the colormap

rel_w = abs(weights) ./ max(weight_matrix(atom_mode, :), [], 2);
[rel_w, id] = sort(rel_w); % strongest drawn on top

fig = figure('Color', 'w', 'Position', [50 50 650 500]);
imagesc(k_grid, f_grid, A, [0 1]);
colormap(gca, 1 - 0.5 * gray(256));
set(gca, 'YDir', 'normal');
hold on
scatter(k_modes(atom_mode(id)), freqs_hz(atom_freq(id)), 25, 1 + rel_w, 'filled');
% One colormap for both: values 0-1 background (grey), 1-2 atoms (red)
colormap(gca, [1 - 0.5 * gray(213); cmap(300:end, :)]);
set(gca, 'CLim', [0 2]);
cb = colorbar('Limits', [1 2], 'Ticks', [1 2], 'TickLabels', {'0', '1'});
cb.Label.String = 'Atom weight (relative to strongest in its mode)';
set(gca, 'TickDir', 'out', 'Box', 'off');
xlabel('Wavenumber k = \surd\lambda (m^{-1})');
ylabel('Frequency (Hz)');
exportgraphics(fig, fullfile(cfg.figure_dir, 'step4_omp_dispersion.png'), 'Resolution', 150);
