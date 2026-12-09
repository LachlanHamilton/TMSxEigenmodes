%% RUN_ALL  Run the full pipeline
%
% Each step saves its results to ./outputs and its figures to
% ./outputs/figures, so any step can also be run on its own once the steps
% before it have been run at least once.
%
%   Step 1  step1_eigenmodes.m          eigenmodes of the cortical surface
%   Step 2  step2_simulation.m          wave model response to a pulse
%   Step 3  step3_mode_decomposition.m  surface activity -> mode weights
%   Step 4  step4_omp.m                 mode weights -> mode-frequency atoms
%
% All parameters are set in get_config.m.
%
% Lachlan HW Hamilton, QIMRB 2024

clear; close all;
pipeline_start = tic;

step1_eigenmodes;
step2_simulation;
step3_mode_decomposition;
step4_omp;

fprintf('\nAll steps finished in %.0f s. Outputs are in %s\n', ...
    toc(pipeline_start), fullfile(fileparts(mfilename('fullpath')), 'outputs'));
