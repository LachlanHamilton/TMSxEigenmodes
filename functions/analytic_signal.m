function z = analytic_signal(x)
%ANALYTIC_SIGNAL  Analytic signal of each column of x (FFT method).
%
%   z = analytic_signal(x)
%
% Returns z = x + i*H{x}, where H is the Hilbert transform, computed along
% the columns of x. Identical to hilbert(x) from the Signal Processing
% Toolbox, so that toolbox is not needed.
%
% Lachlan HW Hamilton, QIMRB 2024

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
