function coeffs = calc_eigendecomposition(data, eigenmodes)
%CALC_EIGENDECOMPOSITION  Project data onto eigenmodes (least squares).
%
%   coeffs = calc_eigendecomposition(data, eigenmodes)
%
% Finds the mode weights a that best reconstruct the data, data ~ M*a,
% in the least-squares sense:
%       a = (M'M)^-1 M' data
% This is the Moore-Penrose pseudo-inverse. For orthonormal modes M'M = I
% and this reduces to a = M' data, but the general form is used so that it
% also works if the modes are not exactly orthonormal (e.g. after masking
% or sub-sampling vertices).
%
% Inputs:
%   data       - [V x T] data, V vertices by T time points (or maps)
%   eigenmodes - [V x N] eigenmodes
% Output:
%   coeffs     - [N x T] mode weights a_mu(t)
%
% Original: James Pang, Monash University, 2022
% Simplified (matrix method only): Lachlan HW Hamilton, QIMRB 2024

coeffs = (eigenmodes.' * eigenmodes) \ (eigenmodes.' * data);

end
