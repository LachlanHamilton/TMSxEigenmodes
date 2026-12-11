function cfg = get_config()
%GET_CONFIG  All paths and parameters, in one place.
%
% Everything is on the left hemisphere of the fs_LR 32k surface.
%
% Written by Claude Code (Opus 5.5).

%% Paths
cfg.root = fileparts(mfilename('fullpath'));
addpath(fullfile(cfg.root, 'functions'));
if isempty(which('hilbert')) % Signal Processing Toolbox not installed
    addpath(fullfile(cfg.root, 'functions', 'no_signal_toolbox'));
end

cfg.surface_file = fullfile(cfg.root, 'data', 'fsLR_32k_lh_surface.mat');
cfg.output_dir   = fullfile(cfg.root, 'outputs');
cfg.figure_dir   = fullfile(cfg.root, 'figures');
if ~exist(cfg.output_dir, 'dir'); mkdir(cfg.output_dir); end
if ~exist(cfg.figure_dir, 'dir'); mkdir(cfg.figure_dir); end

cfg.eigenmode_file  = fullfile(cfg.output_dir, 'step1_eigenmodes.mat');
cfg.simulation_file = fullfile(cfg.output_dir, 'step2_simulation.mat');
cfg.weights_file    = fullfile(cfg.output_dir, 'step3_mode_weights.mat');
cfg.omp_file        = fullfile(cfg.output_dir, 'step4_omp.mat');

%% Data to analyse (steps 3 and 4)
% A .mat file with `data` [32492 x T] on the fs_LR 32k left hemisphere and
% `t` [1 x T] in seconds, sampled at 1 kHz. By default, the simulation
% from step 2.
cfg.data_file = cfg.simulation_file;

%% Step 1: eigenmodes
cfg.n_modes = 250;

%% Step 2: simulation (paper values)
cfg.param.rs      = 84e-3;   % axonal range [m]
cfg.param.gamma_s = 25;      % damping rate [s^-1]
cfg.param.G       = 0.88;    % corticothalamic gain
cfg.param.Tau     = 85e-3;   % corticothalamic delay [s]
cfg.param.tstep   = 0.5e-3;  % [s]
cfg.param.tmax    = 0.3;     % [s]

% Gaussian pulse: best fit to the occipital condition (width and centre in
% mm); amplitude is arbitrary. Applied for 0.5 ms.
cfg.pulse.r0    = [-9.79, -116.20, 27.36]; % Loaction of stimulation
cfg.pulse.width = 10.47; % Gaussian width (sigma)
cfg.pulse.amp   = 1; % Maximum amplitude
cfg.pulse.t     = 0.5e-3; % Duration of the pulse input

%% Step 4: OMP (paper values, in the units of spacetime_decomp_omp_input_freqs)
cfg.omp.n_modes = 75;
cfg.omp.freqs   = 0:16;      % cycles per window: 0-64 Hz for a 250 ms window
cfg.omp.decay   = 0.012;     % per sample: 12 s^-1 at 1 kHz
cfg.omp.n_atoms = 225;
cfg.omp.n_time  = 250;       % window length [samples]
cfg.omp.t_start = 0;         % window start [s]

%% Figures
cfg.plot.n_eigenmodes = 8;
cfg.plot.snapshots_ms = [5 10 20 40 80 90 150];
cfg.plot.n_mode_ts    = 30;  % modes in the mode time-series figure
cfg.plot.n_atoms      = 4;   % atoms shown individually
cfg.plot.map_modes    = 40;  % modes in the mode-frequency map
cfg.plot.map_max_hz   = 40;  % highest frequency in the mode-frequency map

end
