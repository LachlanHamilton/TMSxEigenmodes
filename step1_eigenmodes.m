%% STEP 1: Eigenmodes of the left-hemisphere surface
% Saves outputs/step1_eigenmodes.mat and figures/step1_eigenmodes.png
%
% Written by Lachlan HW Hamilton, QIMR Berghoger, 2026
% using Claude Code (Opus 5.5) to adapt original repository.

% Load parameters and surfaces
cfg = get_config();
load(cfg.surface_file, 'mesh', 'cortex_mask');

% Create Laplacian from surface
L = create_laplacian_from_mesh(mesh);
% Calculate eigenmodes from Laplacian with medial wall removed
[eigenmodes, eigenvalues] = calculate_eigenmodes(L, cfg.n_modes, cortex_mask);
[eigenvalues, order] = sort(abs(eigenvalues)); % [mm^-2], as in Analysis_Full_Pipeline.m
eigenmodes = eigenmodes(:, order);
save(cfg.eigenmode_file, 'eigenmodes', 'eigenvalues', 'mesh', 'cortex_mask');

%% Figure: first eigenmodes
n = cfg.plot.n_eigenmodes;
[fig, ax] = brain_axes_grid(2, n, compose('Mode %d', 1:n), {'Lateral', 'Medial'}, '');
for k = 1:n
    axes(ax(1, k)); plot_brain_surface(mesh, eigenmodes(:, k), 'lateral'); 
    axes(ax(2, k)); plot_brain_surface(mesh, eigenmodes(:, k), 'medial');  
end
exportgraphics(fig, fullfile(cfg.figure_dir, 'step1_eigenmodes.png'), 'Resolution', 150);
