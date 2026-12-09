function result = omp_mode_frequency(mode_ts, freqs_hz, decay, dt, n_atoms)
%OMP_MODE_FREQUENCY  Decompose mode time-series into mode-frequency atoms.
%
%   result = omp_mode_frequency(mode_ts, freqs_hz, decay, dt, n_atoms)
%
% Orthogonal matching pursuit (OMP) with a dictionary of "atoms". Each atom
% is one eigenmode mu oscillating as a damped cosine at one frequency f:
%       atom_{mu,f}(t) = exp(-decay*t) * cos(2*pi*f*t)   in mode mu only
% Each atom is flattened over [modes x time] (mode 1 at all times, then
% mode 2, ...), normalised, and made complex with the analytic signal so
% that its fitted weight carries a phase. As in the paper, the analytic
% signal is taken over the whole flattened [modes x time] vector.
%
% At each iteration:
%   1) the residual is projected onto every atom, and the atom with the
%      largest |projection| that has not been used yet is selected;
%   2) the complex weights of ALL selected atoms are re-fitted by least
%      squares, and the residual is updated. The fit is
%           fit = 2*real(atoms * weights)
%
% Implementation note: the full complex dictionary is never stored (it
% would be [N*T x N*F]). Because the analytic-signal operator is Hermitian,
% projecting the residual r onto every complex atom equals projecting
% conj(analytic_signal(r)) onto the real atoms, which are block-sparse.
% This gives the same result as building the dictionary explicitly (as in
% the paper), using far less memory and time.
%
% Inputs:
%   mode_ts  - [N x T] mode time-series a_mu(t)
%   freqs_hz - [1 x F] atom frequencies [Hz]
%   decay    - atom decay rate [s^-1]
%   dt       - sampling interval of mode_ts [s]
%   n_atoms  - number of atoms to select
% Output struct fields:
%   order        - [n_atoms x 1] dictionary index of each selected atom,
%                  most important first
%   weights      - [n_atoms x 1] complex weight of each selected atom
%   W            - [n_atoms x 1] |projection| at selection
%   unexplained  - [1 x n_atoms] residual norm as % of signal norm, after
%                  each atom is added
%   atom_mode    - [N*F x 1] mode index of every dictionary atom
%   atom_freq    - [N*F x 1] frequency index of every dictionary atom
%   rank_matrix  - [N x F] selection order of each mode-frequency pair
%                  (0 = not selected)
%   weight_matrix- [N x F] |weight| of each mode-frequency pair (0 = not selected)
%   atom_fit     - [n_atoms x T] each selected atom's fitted time course in
%                  its own mode
%   recon_ts     - [N x T] reconstructed mode time-series
%
% Original: Nathan Stevenson, QIMRB 2024
% Modified: Lachlan HW Hamilton, QIMRB 2024

[n_modes, n_t] = size(mode_ts);
n_freqs = numel(freqs_hz);
t = (0:n_t-1).' * dt;

% Real, unit-norm time course of every frequency [T x F]. The atom for
% (mode m, frequency f) is time_courses(:, f) in block m and zero elsewhere.
time_courses = exp(-decay * t) .* cos(2*pi * t * freqs_hz(:).');
time_courses = time_courses ./ vecnorm(time_courses);

% Dictionary ordering: frequency in the outer loop, mode in the inner
atom_mode = repmat((1:n_modes).', n_freqs, 1);
atom_freq = repelem((1:n_freqs).', n_modes);

% Flattened signal (same ordering as the atoms)
signal = reshape(mode_ts.', [], 1);

order = zeros(n_atoms, 1);
W = zeros(n_atoms, 1);
unexplained = zeros(1, n_atoms);
atoms = complex(zeros(n_modes * n_t, n_atoms));
% Least squares is updated incrementally: atoms(:,1:k) = Q*R, with Q
% orthonormal, so the weights are R \ (Q'*signal).
Q = complex(zeros(n_modes * n_t, n_atoms));
R = complex(zeros(n_atoms));
Qs = complex(zeros(n_atoms, 1));
residual = signal;

for it = 1:n_atoms
    % 1) Project the residual onto every atom and select the best
    z = reshape(conj(analytic_signal(residual)), n_t, n_modes);
    projs = time_courses.' * z;          % [F x N]
    projs = reshape(projs.', [], 1);     % dictionary ordering
    projs(order(1:it-1)) = 0;            % never pick an atom twice
    [W(it), order(it)] = max(abs(projs));

    % Build the selected complex atom
    atom = zeros(n_t, n_modes);
    atom(:, atom_mode(order(it))) = time_courses(:, atom_freq(order(it)));
    atoms(:, it) = analytic_signal(atom(:));

    % 2) Re-fit all selected atoms and update the residual.
    % Orthogonalise the new atom against the previous ones (two passes of
    % Gram-Schmidt for numerical stability), then solve R*weights = Q'*s.
    % (Columns of Q not yet filled are zero, so the full Q is used
    % to avoid copying sub-matrices.)
    q = atoms(:, it);
    for pass = 1:2
        h = Q' * q;
        q = q - Q * h;
        R(:, it) = R(:, it) + h;
    end
    R(it, it) = norm(q);
    Q(:, it) = q / R(it, it);
    Qs(it) = Q(:, it)' * signal;
    weights = R(1:it, 1:it) \ Qs(1:it);
    residual = signal - 2 * real(Q * Qs);
    unexplained(it) = norm(residual) / norm(signal) * 100;
end

%% Summaries
rank_matrix = zeros(n_modes, n_freqs);
weight_matrix = zeros(n_modes, n_freqs);
atom_fit = zeros(n_atoms, n_t);
for k = 1:n_atoms
    m = atom_mode(order(k));
    rank_matrix(m, atom_freq(order(k))) = k;
    weight_matrix(m, atom_freq(order(k))) = abs(weights(k));
    fit_k = reshape(2 * real(atoms(:, k) * weights(k)), n_t, n_modes);
    atom_fit(k, :) = fit_k(:, m);
end
recon_ts = reshape(2 * real(atoms * weights), n_t, n_modes).';

result = struct('order', order, 'weights', weights, 'W', W, ...
    'unexplained', unexplained, 'atom_mode', atom_mode, 'atom_freq', atom_freq, ...
    'rank_matrix', rank_matrix, 'weight_matrix', weight_matrix, ...
    'atom_fit', atom_fit, 'recon_ts', recon_ts);

end
