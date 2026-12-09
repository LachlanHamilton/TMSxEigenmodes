function results = analyse_data(data_file, opts)
%ANALYSE_DATA  Eigenmode decomposition and OMP of your own data.
%
%   results = analyse_data(data_file, 'fs', 1000)
%   results = analyse_data(data_file, 'fs', 1000, 't_start', 0.02)
%
% Runs steps 3 and 4 of the pipeline on a time-series that is already on
% the fs_LR 32k left-hemisphere surface (see "Analysing your own data" in
% README.md for how to get it there):
%   1) eigenmode decomposition of every time point -> a_mu(t)
%   2) OMP on a window of the mode time-series (cfg.omp.window_s long,
%      starting at t_start), with the settings in get_config.m (cfg.omp)
%
% Inputs:
%   data_file - .mat (variable `data` [V x T], optional `t` [s]) or a
%               GIFTI metric file (.func.gii); see load_surface_data.m
%   'fs'      - sampling rate [Hz]. Not needed if the .mat file has `t`.
%   't_start' - start of the OMP window [s], in the same time base as `t`
%               (or from the first sample if there is no `t`). Default:
%               the first sample. The paper used the 250 ms after the
%               first global peak of the response.
%
% Saves (in outputs/<data file name>/):
%   results.mat  - mode_weights, t, recon_corr, omp_result, mode_ts,
%                  freqs_hz, t_ms
%   figures      - mode time-series, OMP atoms, mode-frequency map,
%                  dispersion relation
%
% Eigenmodes come from step 1 (computed if outputs/step1_eigenmodes.mat
% doesn't exist yet).
%
% Lachlan HW Hamilton, QIMRB 2024

arguments
    data_file (1,:) char
    opts.fs (1,1) double = NaN
    opts.t_start (1,1) double = NaN
end

cfg = get_config();
[~, name] = fileparts(data_file);
name = erase(name, {'.func', '.shape'});
out_dir = fullfile(cfg.output_dir, name);
if ~exist(out_dir, 'dir'); mkdir(out_dir); end

%% Eigenmodes
if ~exist(cfg.eigenmode_file, 'file')
    fprintf('No eigenmodes yet: running step 1 first.\n');
    step1_eigenmodes;
end
E = load(cfg.eigenmode_file, 'eigenmodes', 'eigenvalues', 'surf');

%% Load the data
[data, t] = load_surface_data(data_file, E.surf.cortex_mask);
if isempty(t)
    if isnan(opts.fs)
        error('analyse_data:fs', 'Give the sampling rate, e.g. analyse_data(file, ''fs'', 1000).');
    end
    t = (0:size(data, 2) - 1) / opts.fs;
end
dt = median(diff(t));
fprintf('Loaded %s: %d vertices x %d samples (%.0f Hz)\n', data_file, size(data, 1), size(data, 2), 1/dt);

%% 1) Eigenmode decomposition
mode_weights = calc_eigendecomposition(data, E.eigenmodes);

% How well do the modes represent the data? Spatial correlation between
% the data and its reconstruction at each time point (cortex only).
recon = E.eigenmodes * mode_weights;
m = E.surf.cortex_mask;
recon_corr = zeros(1, numel(t));
for k = 1:numel(t)
    c = corrcoef(data(m, k), recon(m, k));
    recon_corr(k) = c(1, 2);
end
fprintf('Reconstruction with %d modes: mean spatial correlation r = %.3f\n', ...
    size(E.eigenmodes, 2), mean(recon_corr, 'omitnan'));
clear recon

%% 2) OMP on the chosen window
opt = cfg.omp;
if isnan(opts.t_start); i0 = 1; else; [~, i0] = min(abs(t - opts.t_start)); end
n_t = round(opt.window_s / dt);
if i0 + n_t - 1 > numel(t)
    error('analyse_data:window', ['The OMP window (%.0f ms from t = %.0f ms) runs past the end ' ...
        'of the data. Change t_start or cfg.omp.window_s.'], opt.window_s * 1e3, t(i0) * 1e3);
end
win = i0:(i0 + n_t - 1);
mode_ts = mode_weights(1:opt.n_modes, win);
t_ms = (t(win) - t(i0)) * 1e3;
freqs_hz = opt.freqs_hz;

fprintf('OMP: %d modes x %d frequencies, %d atoms, window %.0f-%.0f ms...\n', ...
    opt.n_modes, numel(freqs_hz), opt.n_atoms, t(win([1 end])) * 1e3);
omp_result = omp_mode_frequency(mode_ts, freqs_hz, opt.decay, dt, opt.n_atoms);
fprintf('OMP: unexplained signal after %d atoms = %.1f%%\n', opt.n_atoms, omp_result.unexplained(end));

save(fullfile(out_dir, 'results.mat'), 'mode_weights', 't', 'recon_corr', ...
    'omp_result', 'mode_ts', 'freqs_hz', 't_ms');

%% Figures
title_name = strrep(name, '_', '\_');
fig = plot_mode_timeseries(mode_weights, t * 1e3, cfg.plot.n_mode_timeseries, ...
    sprintf('%s: eigenmode time-series', title_name));
exportgraphics(fig, fullfile(out_dir, 'mode_timeseries.png'), 'Resolution', 150);

fig = plot_omp_atoms(E.surf, E.eigenmodes, omp_result, mode_ts, t_ms, freqs_hz, ...
    cfg.plot.n_example_atoms);
exportgraphics(fig, fullfile(out_dir, 'omp_atoms.png'), 'Resolution', 150);

fig = plot_mode_frequency_map(omp_result, freqs_hz, ...
    sprintf('%s: OMP atoms (%d of %d)', title_name, opt.n_atoms, numel(omp_result.atom_mode)));
exportgraphics(fig, fullfile(out_dir, 'omp_mode_frequency.png'), 'Resolution', 150);

fig = plot_dispersion(omp_result, E.eigenvalues, freqs_hz, cfg.model, ...
    sprintf('%s: dispersion relation', title_name));
exportgraphics(fig, fullfile(out_dir, 'omp_dispersion.png'), 'Resolution', 150);

fprintf('Saved results and figures in %s\n', out_dir);

results = struct('mode_weights', mode_weights, 't', t, 'recon_corr', recon_corr, ...
    'omp_result', omp_result, 'mode_ts', mode_ts, 'freqs_hz', freqs_hz, 't_ms', t_ms);

end
