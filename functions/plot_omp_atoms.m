function fig = plot_omp_atoms(surf, eigenmodes, omp_result, mode_ts, t_ms, freqs_hz, n_show)
%PLOT_OMP_ATOMS  The first atoms selected by OMP.
%
%   fig = plot_omp_atoms(surf, eigenmodes, omp_result, mode_ts, t_ms, freqs_hz, n_show)
%
% Each column shows one atom: its eigenmode (lateral and medial views) and,
% below, the atom's fitted time course against that mode's time-series.
%
% Inputs:
%   surf, eigenmodes - from step 1
%   omp_result       - output of omp_mode_frequency.m
%   mode_ts          - [N x T] the mode time-series given to the OMP
%   t_ms             - [1 x T] time [ms]
%   freqs_hz         - atom frequencies [Hz]
%   n_show           - number of atoms to show
%
% Lachlan HW Hamilton, QIMRB 2024

col_labels = cell(1, n_show);
for k = 1:n_show
    id = omp_result.order(k);
    col_labels{k} = sprintf('#%d: mode %d, %g Hz', k, ...
        omp_result.atom_mode(id), freqs_hz(omp_result.atom_freq(id)));
end
line_h = 170; % px for the time-course row
[fig, ax, lay] = brain_axes_grid(2, n_show, col_labels, {'Lateral', 'Medial'}, ...
    'First atoms selected by OMP', line_h);

for k = 1:n_show
    mu = omp_result.atom_mode(omp_result.order(k));

    axes(ax(1, k)); %#ok<LAXES>
    plot_brain_surface(surf.mesh, eigenmodes(:, mu), 'lateral');
    axes(ax(2, k)); %#ok<LAXES>
    plot_brain_surface(surf.mesh, eigenmodes(:, mu), 'medial');

    x = lay.left + (k - 1) * lay.panel_w;
    axes(fig, 'Units', 'normalized', 'Position', ...
        [(x + 35) / lay.W, 45 / lay.H, (lay.panel_w - 45) / lay.W, (line_h - 60) / lay.H]);
    plot(t_ms, mode_ts(mu, :), 'Color', [0.6 0.6 0.6], 'LineWidth', 1.5);
    hold on
    plot(t_ms, omp_result.atom_fit(k, :), 'Color', [0.70 0.09 0.17], 'LineWidth', 1.2);
    xlim(t_ms([1 end]));
    xlabel('Time (ms)');
    if k == 1
        ylabel('a_\mu(t)');
        legend({'Mode', 'Atom'}, 'Location', 'best', 'Box', 'off', 'FontSize', 8);
    end
    set(gca, 'FontSize', 9, 'Box', 'off');
end

end
