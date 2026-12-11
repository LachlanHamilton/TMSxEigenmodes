function z = hilbert(x)
%HILBERT  Analytic signal of each column of x (FFT method).
%
% Replacement for hilbert() from the Signal Processing Toolbox. It is only
% added to the path (by get_config.m) when that toolbox is not installed.
% Gives the same result as the toolbox version: z = x + i*H{x}, computed
% along the columns of x.
%
% Written by Claude Code (Opus 5.5).

n = size(x, 1);
X = fft(x, [], 1);

% Keep DC (and Nyquist if n is even), double positive frequencies,
% zero negative frequencies
h = zeros(n, 1);
if mod(n, 2) == 0
    h([1, n/2 + 1]) = 1;
    h(2:n/2) = 2;
else
    h(1) = 1;
    h(2:(n + 1)/2) = 2;
end

z = ifft(X .* h, [], 1);

end
