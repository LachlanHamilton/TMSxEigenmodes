%% STEP 4: Orthogonal matching pursuit (OMP) on the mode time-series
%
% Decomposes the eigenmode time-series from step 3 into a sparse set of
% "atoms": each atom is one eigenmode oscillating at one frequency with a
% fixed decay. OMP greedily picks the atoms that explain the most signal,
% giving a mode-by-frequency description of the response. Plotting each
% atom's frequency against its mode's wavenumber shows the dispersion
% relation of the waves.
%
% Settings are in get_config.m (cfg.omp).
%
% Requires: outputs/step1_eigenmodes.mat, outputs/step3_mode_weights.mat
% Saves:    outputs/step4_omp.mat
%             omp_result  struct from omp_mode_frequency.m
%             mode_ts     [N x T] the mode time-series that was decomposed
%             freqs_hz    atom frequencies [Hz]
%             t_ms        [1 x T] time [ms]
% Figures:  outputs/figures/step4_omp_atoms.png
%           outputs/figures/step4_omp_mode_frequency.png
%           outputs/figures/step4_omp_dispersion.png
%
% Lachlan HW Hamilton, QIMRB 2024

cfg = get_config();
opt = cfg.omp;

%% Load the mode time-series
if ~exist(cfg.weights_file, 'file')
    error('Step 4 needs %s. Run step3_mode_decomposition.m first.', cfg.weights_file);
end
load(cfg.weights_file, 'mode_weights', 't');
load(cfg.eigenmode_file, 'surf', 'eigenmodes', 'eigenvalues');

dt = t(2) - t(1);
n_t = round(opt.window_s / dt);
mode_ts = mode_weights(1:opt.n_modes, 1:n_t);
t_ms = t(1:n_t) * 1e3;
freqs_hz = opt.freqs_hz;

%% Run OMP
fprintf('Step 4: OMP with %d modes x %d frequencies, selecting %d atoms...\n', ...
    opt.n_modes, numel(freqs_hz), opt.n_atoms);
tic
omp_result = omp_mode_frequency(mode_ts, freqs_hz, opt.decay, dt, opt.n_atoms);
fprintf('Step 4: done in %.1f s; unexplained signal after %d atoms = %.1f%%\n', ...
    toc, opt.n_atoms, omp_result.unexplained(end));

save(cfg.omp_file, 'omp_result', 'mode_ts', 'freqs_hz', 't_ms');
fprintf('Step 4: saved %s\n', cfg.omp_file);

%% Figures
fig = plot_omp_atoms(surf, eigenmodes, omp_result, mode_ts, t_ms, freqs_hz, ...
    cfg.plot.n_example_atoms);
exportgraphics(fig, fullfile(cfg.figure_dir, 'step4_omp_atoms.png'), 'Resolution', 150);

fig = plot_mode_frequency_map(omp_result, freqs_hz, ...
    sprintf('OMP atoms (%d of %d)', opt.n_atoms, numel(omp_result.atom_mode)));
exportgraphics(fig, fullfile(cfg.figure_dir, 'step4_omp_mode_frequency.png'), 'Resolution', 150);

fig = plot_dispersion(omp_result, eigenvalues, freqs_hz, cfg.model, ...
    'Dispersion relation: simulation');
exportgraphics(fig, fullfile(cfg.figure_dir, 'step4_omp_dispersion.png'), 'Resolution', 150);
