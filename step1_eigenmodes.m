%% STEP 1: Geometric eigenmodes of the cortical surface
%
% Builds a Laplacian on the left-hemisphere fs_LR 32k white surface,
% removes the medial wall, and calculates the eigenmodes (the spatial
% patterns that solve the Helmholtz equation on the surface).
%
% Saves:   outputs/step1_eigenmodes.mat
%            eigenmodes   [V x N]  eigenmodes (V = 32492 vertices)
%            eigenvalues  [N x 1]  in mm^-2 (positive, ascending)
%            surf                  mesh and cortex mask
% Figure:  outputs/figures/step1_eigenmodes.png
%
% Lachlan HW Hamilton, QIMRB 2024

cfg = get_config();

%% Load the surface
surf = load_surface(cfg);

%% Calculate the eigenmodes
fprintf('Step 1: calculating %d eigenmodes...\n', cfg.n_modes);
tic
L = create_laplacian_from_mesh(surf.mesh);
[eigenmodes, eigenvalues] = calculate_eigenmodes(L, cfg.n_modes, surf.cortex_mask);
clear L
fprintf('Step 1: done in %.0f s\n', toc);

save(cfg.eigenmode_file, 'eigenmodes', 'eigenvalues', 'surf');
fprintf('Step 1: saved %s\n', cfg.eigenmode_file);

%% Plot the first few eigenmodes (lateral and medial)
n_plot = cfg.plot.n_eigenmodes;
col_labels = arrayfun(@(k) sprintf('Mode %d', k), 1:n_plot, 'UniformOutput', false);
[fig, ax] = brain_axes_grid(2, n_plot, col_labels, {'Lateral', 'Medial'}, ...
    'First eigenmodes of the left hemisphere');

for k = 1:n_plot
    axes(ax(1, k)); %#ok<LAXES>
    plot_brain_surface(surf.mesh, eigenmodes(:, k), 'lateral');
    axes(ax(2, k)); %#ok<LAXES>
    plot_brain_surface(surf.mesh, eigenmodes(:, k), 'medial');
end

exportgraphics(fig, fullfile(cfg.figure_dir, 'step1_eigenmodes.png'), 'Resolution', 150);
