function [mode_activity, t] = simulate_wave_model(eigenvalues, mode_input, param)
%SIMULATE_WAVE_MODEL  Corticothalamic damped wave model, solved per mode.
%
%   [mode_activity, t] = simulate_wave_model(eigenvalues, mode_input, param)
%
% Each eigenmode mu with eigenvalue lambda_mu evolves independently as
%
%  [ (1/g^2) d^2/dt^2 + (2/g) d/dt + 1 + r^2 lambda_mu ] a_mu(t)
%                                       = G a_mu(t - tau) + q_mu(t)
%
% where g = gamma_s (damping rate), r = r_s (axonal range), G is the
% corticothalamic loop gain with delay tau, and q_mu(t) is the input
% projected onto mode mu. The equation is solved in the frequency domain:
%
%   A_mu(w) = g^2 Q_mu(w) / ( -w^2 - 2i g w + g^2 (1 + r^2 lambda_mu)
%                             - g^2 G exp(i w tau) )
%
% using the convention F{y(t)} = int y(t) exp(+i w t) dt (see
% coord2freq_1D / freq2coord_1D).
%
% The input is placed immediately before t = 0 (its last sample sits at
% t = -tstep), on a time axis running from -tmax to tmax so that the
% Fourier transform is centred on zero. Only t >= 0 is returned.
%
% Inputs:
%   eigenvalues - [N x 1] eigenvalues in m^-2 (positive)
%   mode_input  - [N x T_in] input projected onto the modes, sampled at
%                 param.tstep. Usually a short pulse (T_in = 1).
%   param       - struct with fields (SI units):
%                 r_s, gamma_s, G, tau, tstep, tmax
% Outputs:
%   mode_activity - [N x T] mode time-series a_mu(t), t = 0:tstep:tmax
%   t             - [1 x T] time vector [s]
%
% Original: James Pang, Monash University, 2022
% Modified (thalamic loop, history input): Lachlan HW Hamilton, QIMRB 2024

g   = param.gamma_s;
r   = param.r_s;
G   = param.G;
tau = param.tau;

n_modes = numel(eigenvalues);
lambda = eigenvalues(:);

% Time axis centred on zero
t_full = -param.tmax:param.tstep:param.tmax;
n_t = numel(t_full);
[~, t0_ind] = min(abs(t_full));

% Place the input just before t = 0
n_in = size(mode_input, 2);
input_full = zeros(n_modes, n_t);
input_full(:, (t0_ind - n_in):(t0_ind - 1)) = mode_input;

% Angular frequencies matching the FFT ordering used in coord2freq_1D
w_samp = 2*pi / param.tstep;
w = w_samp / n_t * ((0:n_t-1) - n_t/2);

% Transfer function for every mode [n_modes x n_t]
A = g^2 ./ ( -w.^2 - 1i*2*g.*w ...
             + g^2 ...
             + r^2 * g^2 .* lambda ...
             - g^2 * G .* exp(1i .* w * tau) );

input_fft = coord2freq_1D(input_full, w);
mode_activity = real(freq2coord_1D(input_fft .* A, w));

% Keep t >= 0
mode_activity = mode_activity(:, t0_ind:end);
t = t_full(t0_ind:end);

end
