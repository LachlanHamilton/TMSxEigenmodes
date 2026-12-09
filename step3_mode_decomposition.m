%% STEP 3: Decompose a spatiotemporal signal into eigenmode weights
%
% Takes activity on the surface, phi(r,t) [V x T], and finds the weight of
% each eigenmode at each time, a_mu(t), such that
%       phi(r,t) ~ sum_mu a_mu(t) psi_mu(r)
% by least squares (see calc_eigendecomposition.m).
%
% Here the input is the simulation from step 2. In the paper the same
% operation is applied to source-reconstructed spTMS-EEG that has been
% mapped onto this surface. To analyse your own data, use analyse_data.m.
%
% Requires: outputs/step1_eigenmodes.mat, outputs/step2_simulation.mat
% Saves:    outputs/step3_mode_weights.mat
%             mode_weights  [N x T]  a_mu(t)
%             t             [1 x T]  time [s]
% Figure:   outputs/figures/step3_mode_timeseries.png
%
% Lachlan HW Hamilton, QIMRB 2024

cfg = get_config();

%% Load eigenmodes and the signal to decompose
if ~exist(cfg.eigenmode_file, 'file')
    error('Step 3 needs %s. Run step1_eigenmodes.m first.', cfg.eigenmode_file);
end
if ~exist(cfg.simulation_file, 'file')
    error('Step 3 needs %s. Run step2_simulation.m first.', cfg.simulation_file);
end
load(cfg.eigenmode_file, 'eigenmodes');
sim = load(cfg.simulation_file, 'vertex_activity', 'mode_activity', 't');

vertex_activity = double(sim.vertex_activity);
t = sim.t;

%% Decompose
fprintf('Step 3: decomposing %d time points onto %d modes...\n', size(vertex_activity, 2), size(eigenmodes, 2));
mode_weights = calc_eigendecomposition(vertex_activity, eigenmodes);

% Sanity check: for the simulation we know the true mode time-series.
% The only difference should be from saving vertex_activity in single
% precision.
rel_err = norm(mode_weights - sim.mode_activity, 'fro') / norm(sim.mode_activity, 'fro');
fprintf('Step 3: relative difference from simulated mode activity = %.1e\n', rel_err);

save(cfg.weights_file, 'mode_weights', 't');
fprintf('Step 3: saved %s\n', cfg.weights_file);

%% Plot mode time-series: modes on the y axis, time on the x axis
n_plot = cfg.plot.n_mode_timeseries;
fig = plot_mode_timeseries(mode_weights, t * 1e3, n_plot, ...
    sprintf('Eigenmode time-series, first %d modes', n_plot));
xlabel('Time after pulse (ms)');
exportgraphics(fig, fullfile(cfg.figure_dir, 'step3_mode_timeseries.png'), 'Resolution', 150);
