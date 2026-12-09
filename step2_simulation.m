%% STEP 2: Simulate the cortical response to a TMS-like pulse
%
% Applies a brief 3D Gaussian pulse over the occipital cortex and simulates
% the response with the corticothalamic damped wave model. The model is
% solved mode-by-mode with the eigenmodes from step 1, then projected back
% onto the surface.
%
% To use a different initial condition, replace `input_map` below with any
% [V x 1] map over the surface (or a [V x T_in] input history).
%
% Requires: outputs/step1_eigenmodes.mat (run step1_eigenmodes.m first)
% Saves:    outputs/step2_simulation.mat
%             vertex_activity  [V x T]  simulated activity (single)
%             mode_activity    [N x T]  mode time-series from the model
%             t                [1 x T]  time [s], sampled at output_dt
%             input_map        [V x 1]  the initial pulse
%             cfg                       all parameters used
% Figure:   outputs/figures/step2_simulation.png
%
% Lachlan HW Hamilton, QIMRB 2024

cfg = get_config();

%% Load the eigenmodes
if ~exist(cfg.eigenmode_file, 'file')
    error('Step 2 needs %s. Run step1_eigenmodes.m first.', cfg.eigenmode_file);
end
load(cfg.eigenmode_file, 'eigenmodes', 'eigenvalues', 'surf');

%% Initial condition: occipital Gaussian pulse, held for stim.duration
stim = cfg.stim;
input_map = gaussian_pulse_3D(surf.mesh.Vertices, stim.amplitude, stim.centre_mm, stim.width_mm);
input_map(~surf.cortex_mask) = 0; % modes are zero here anyway; tidier plot

n_pulse = ceil(stim.duration / cfg.time.tstep);
input_history = repmat(input_map, 1, n_pulse);

% Project the input onto the modes
mode_input = calc_eigendecomposition(input_history, eigenmodes);

%% Simulate
param = cfg.model;
param.tstep = cfg.time.tstep;
param.tmax  = cfg.time.tmax;

lambda = eigenvalues * 1e6;   % mesh is in mm: mm^-2 -> m^-2

fprintf('Step 2: simulating %d modes for %.0f ms...\n', numel(lambda), 1e3*param.tmax);
tic
[mode_activity, t] = simulate_wave_model(lambda, mode_input, param);

% Down-sample to the output rate (1 ms, as for the EEG data)
n_skip = round(cfg.time.output_dt / cfg.time.tstep);
mode_activity = mode_activity(:, 1:n_skip:end);
t = t(1:n_skip:end);

% Back to the surface (single precision keeps the file small)
vertex_activity = single(eigenmodes * mode_activity);
fprintf('Step 2: done in %.1f s\n', toc);

save(cfg.simulation_file, 'vertex_activity', 'mode_activity', 't', 'input_map', 'cfg');
fprintf('Step 2: saved %s\n', cfg.simulation_file);

%% Plot snapshots (lateral and medial); colour scaled per panel
t_ms = round(t * 1e3);
snap_ms = cfg.plot.snapshot_times_ms;
n_cols = numel(snap_ms) + 1;

col_labels = [{'Input pulse'}, arrayfun(@(s) sprintf('t = %d ms', s), snap_ms, 'UniformOutput', false)];
[fig, ax] = brain_axes_grid(2, n_cols, col_labels, {'Lateral', 'Medial'}, ...
    {'Simulated response to an occipital pulse', '(colour scaled per panel)'});

for k = 1:n_cols
    if k == 1
        snap = input_map;
    else
        [~, id_t] = min(abs(t_ms - snap_ms(k - 1)));
        snap = double(vertex_activity(:, id_t));
    end
    c_max = max(abs(snap));
    axes(ax(1, k)); %#ok<LAXES>
    plot_brain_surface(surf.mesh, snap, 'lateral', c_max);
    axes(ax(2, k)); %#ok<LAXES>
    plot_brain_surface(surf.mesh, snap, 'medial', c_max);
end

exportgraphics(fig, fullfile(cfg.figure_dir, 'step2_simulation.png'), 'Resolution', 150);
