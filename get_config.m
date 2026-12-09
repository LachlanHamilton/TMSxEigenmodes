function cfg = get_config()
%GET_CONFIG  All paths and parameters for the pipeline, in one place.
%
%   cfg = get_config()
%
% Every step script calls this first, so each step can be run on its own.
% Change values here (not inside the step scripts) to alter the pipeline.
%
% Everything is on the LEFT hemisphere only.
%
% Units: the surface mesh is in mm, the wave model is solved in SI units
% (m, s). Conversions are made explicitly where needed.
%
% Lachlan HW Hamilton, QIMRB 2024

%% Paths
cfg.root = fileparts(mfilename('fullpath'));
addpath(fullfile(cfg.root, 'functions'));

cfg.data_dir   = fullfile(cfg.root, 'data');
cfg.output_dir = fullfile(cfg.root, 'outputs');
cfg.figure_dir = fullfile(cfg.output_dir, 'figures');
if ~exist(cfg.figure_dir, 'dir'); mkdir(cfg.figure_dir); end

% Input surface: HCP S1200 group-average left white surface (fs_LR 32k)
cfg.surface_file = fullfile(cfg.data_dir, 'S1200.L.white_MSMAll.32k_fs_LR.surf.gii');
% Cortex mask (1 = cortex, 0 = medial wall), one value per vertex
cfg.mask_file = fullfile(cfg.data_dir, 'fsLR_32k_cortex-lh_mask.txt');

% Intermediate outputs (each step saves one; later steps load them)
cfg.eigenmode_file  = fullfile(cfg.output_dir, 'step1_eigenmodes.mat');
cfg.simulation_file = fullfile(cfg.output_dir, 'step2_simulation.mat');
cfg.weights_file    = fullfile(cfg.output_dir, 'step3_mode_weights.mat');
cfg.omp_file        = fullfile(cfg.output_dir, 'step4_omp.mat');

%% Step 1: eigenmodes
cfg.n_modes = 250;           % as in the paper (250 per hemisphere)

%% Step 2: wave model (corticothalamic damped wave equation)
% Values used in the paper
cfg.model.r_s     = 84e-3;   % mean axonal range [m]
cfg.model.gamma_s = 25;      % damping rate [s^-1]
cfg.model.G       = 0.88;    % corticothalamic loop gain [unitless]
cfg.model.tau     = 85e-3;   % corticothalamic loop delay [s]

% Time
cfg.time.tstep     = 0.5e-3; % simulation time step [s]
cfg.time.tmax      = 0.3;    % simulation length [s]
cfg.time.output_dt = 1e-3;   % saved sampling interval [s] (matches the EEG)

% Initial condition: a single brief 3D Gaussian pulse over the occipital
% cortex. Centre and width are the best fit to the occipital spTMS
% condition in the paper; the amplitude is arbitrary because the model is
% linear.
cfg.stim.centre_mm = [-9.79, -116.20, 27.36]; % [x y z] in mesh coords [mm]
cfg.stim.width_mm  = 10.47;                   % Gaussian s.d. [mm]
cfg.stim.amplitude = 1;                       % arbitrary units
cfg.stim.duration  = 0.5e-3;                  % pulse length [s]

%% Step 4: orthogonal matching pursuit (OMP)
% The paper used 75 modes, 17 frequencies (0-64 Hz in 4 Hz steps) and
% 225 atoms. Here more modes and frequencies are used so the dispersion
% relation is visible (the model's mode 100 resonates at ~65 Hz); this
% takes ~15 s.
cfg.omp.n_modes  = 100;         % first 100 eigenmodes
cfg.omp.freqs_hz = 0:4:72;      % 19 frequencies [Hz]; 4 Hz = 1 / window
cfg.omp.decay    = 12;          % decay rate of every atom [s^-1] (as in the paper)
cfg.omp.window_s = 0.25;        % length of signal decomposed [s] (as in the paper)
cfg.omp.n_atoms  = 300;         % atoms selected by the OMP

%% Plotting
cfg.plot.n_eigenmodes      = 10;                     % modes shown in step 1
cfg.plot.snapshot_times_ms = [5 10 20 40 80 90 150]; % simulation snapshots in step 2
cfg.plot.n_mode_timeseries = 30;                     % modes shown in step 3
cfg.plot.n_example_atoms   = 4;                      % atoms shown in step 4

end
