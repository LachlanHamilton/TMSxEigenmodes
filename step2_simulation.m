%% STEP 2: Simulate the response to an occipital Gaussian pulse
% Follows run_all_simulations.m: the pulse is held for 0.5 ms as the
% history, the model is solved with the Fourier method, and the output is
% down-sampled to 1 kHz.
% Saves outputs/step2_simulation.mat (`data` [V x T], `t` [s]) and
% figures/step2_simulation.png
%
% Written by Lachlan HW Hamilton, QIMR Berghoger, 2026
% using Claude Code (Opus 5.5) to adapt original repository.

cfg = get_config();
load(cfg.eigenmode_file, 'eigenmodes', 'eigenvalues', 'mesh', 'cortex_mask');

% Set up simulation parameters
param = cfg.param;
param.T = 0:param.tstep:param.tmax;
param.tspan = [0, param.tmax];
lambda = eigenvalues .* 1e6; % mm^-2 -> m^-2 (SI units required)

% Input to cortex: set up TMS pulse
u0 = tms_pulse3D(mesh, cfg.pulse.amp, cfg.pulse.r0, cfg.pulse.width, "gaussian");
id_tms_t = ceil(cfg.pulse.t / param.tstep);
history = [(zeros(10*id_tms_t, 1)*u0')', (ones(id_tms_t, 1)*u0')'];

% Run the simulations
[~, sim_activity] = cortex_model_w_thalamus(eigenmodes, lambda, history, param);

% Down-sample to 1 kHz
n_skip = round(1e-3 / param.tstep);
data = sim_activity(:, 1:n_skip:end);
t = param.T(1:n_skip:end);
save(cfg.simulation_file, 'data', 't');

%% Figure: input and snapshots (colour scaled per panel)
snap_ms = cfg.plot.snapshots_ms;
labels = [{'Input'}, compose('%d ms', snap_ms)];
[fig, ax] = brain_axes_grid(2, numel(labels), labels, {'Lateral', 'Medial'}, '');
for k = 1:numel(labels)
    if k == 1
        snap = u0 .* cortex_mask;
    else
        snap = data(:, abs(t*1e3 - snap_ms(k-1)) < 1e-6);
    end
    axes(ax(1, k)); plot_brain_surface(mesh, snap, 'lateral');
    axes(ax(2, k)); plot_brain_surface(mesh, snap, 'medial');  
end
exportgraphics(fig, fullfile(cfg.figure_dir, 'step2_simulation.png'), 'Resolution', 150);
