function fig = plot_dispersion(omp_result, eigenvalues, freqs_hz, model, fig_title)
%PLOT_DISPERSION  OMP atoms as a dispersion relation: frequency vs. wavenumber.
%
%   fig = plot_dispersion(omp_result, eigenvalues, freqs_hz, model, fig_title)
%
% Each mode mu has a wavenumber k_mu = sqrt(lambda_mu). Each selected atom
% is drawn at (k_mu, f), with darker, larger markers for larger weights
% relative to the strongest atom of the same mode, so each mode's dominant
% frequency stands out.
%
% Background: the model's response |A(w, k)| (the transfer function in
% simulate_wave_model.m), normalised at each k. The ridge is the model's
% resonance frequency for each wavenumber. Without the thalamic loop it
% would be the line f = gamma_s * r_s * k / (2*pi).
%
% Inputs:
%   omp_result  - output of omp_mode_frequency.m
%   eigenvalues - eigenvalues of the modes in the OMP [mm^-2]
%   freqs_hz    - atom frequencies [Hz]
%   model       - struct with r_s [m], gamma_s [s^-1], G, tau [s]
%   fig_title   - title string
%
% Lachlan HW Hamilton, QIMRB 2024

n_modes = size(omp_result.weight_matrix, 1);
k_modes = sqrt(abs(eigenvalues(1:n_modes)) * 1e6);   % wavenumber [m^-1]

%% Model response on a grid of (k, f)
k_grid = linspace(0, max(k_modes) * 1.05, 300);
f_grid = linspace(0, max(freqs_hz) + 4, 300);
w = 2*pi * f_grid(:);
g = model.gamma_s;
A = abs(g^2 ./ (-w.^2 - 2i*g*w + g^2 * (1 + model.r_s^2 * k_grid.^2) ...
    - g^2 * model.G * exp(1i * w * model.tau)));
A = A ./ max(A, [], 1);                              % normalise at each k
[~, i_peak] = max(A, [], 1);

fig = figure('Color', 'w', 'Position', [50 50 700 520]);
imagesc(k_grid, f_grid, A);
colormap(gca, flipud(gray(256)) * 0.5 + 0.5);        % white -> mid grey
set(gca, 'YDir', 'normal', 'CLim', [0 1]);
hold on
h_line = plot(k_grid, f_grid(i_peak), '-', 'Color', [0.25 0.25 0.25], 'LineWidth', 1.2);

%% Atoms: weight relative to the strongest atom of the same mode
w_rel = omp_result.weight_matrix ./ max(omp_result.weight_matrix, [], 2);
[mu, fi] = find(w_rel > 0);
v = w_rel(sub2ind(size(w_rel), mu, fi));
[v, order] = sort(v);                                % strongest drawn on top
mu = mu(order); fi = fi(order);
cmap = diverging_colormap(512);
cmap = cmap(300:end, :);                             % light -> dark red
h_atoms = scatter(k_modes(mu), freqs_hz(fi), 8 + 50 * v, ...
    cmap(round(1 + v * (size(cmap, 1) - 1)), :), 'filled', 'MarkerEdgeColor', 'none');

xlabel('Wavenumber k_\mu = \surd\lambda_\mu (m^{-1})');
ylabel('Frequency (Hz)');
xlim(k_grid([1 end]));
ylim(f_grid([1 end]));
set(gca, 'TickDir', 'out', 'Box', 'off', 'FontSize', 10, 'Layer', 'top');
legend([h_line, h_atoms], {'Model resonance', 'OMP atoms (size: weight within mode)'}, ...
    'Location', 'northwest', 'Box', 'off');
title(fig_title, 'FontWeight', 'normal');

end
