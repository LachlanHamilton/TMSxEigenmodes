function [eigenmodes, eigenvalues] = calculate_eigenmodes(L, n_modes, mask)
%CALCULATE_EIGENMODES  Eigenmodes of a Laplacian restricted to a mask.
%
%   [eigenmodes, eigenvalues] = calculate_eigenmodes(L, n_modes, mask)
%
% Solves L*psi = -lambda*psi for the n_modes eigenvalues closest to zero
% (the longest-wavelength modes) on the vertices inside mask.
%
% Boundary condition: L is built on the full surface, then rows/columns
% outside the mask (the medial wall) are removed WITHOUT re-balancing the
% diagonal. This is equivalent to "grounding" the medial wall at 0, so the
% lowest eigenvalue is small but not exactly zero.
%
% Inputs:
%   L        - [V x V] sparse Laplacian from create_laplacian_from_mesh
%   n_modes  - number of modes to calculate
%   mask     - [V x 1] logical, true for vertices to keep (cortex)
% Outputs:
%   eigenmodes  - [V x n_modes], zero outside the mask, unit-norm columns
%   eigenvalues - [n_modes x 1], positive (lambda = -eig(L)), units of L
%
% Lachlan HW Hamilton, QIMRB 2024

L_mask = L(mask, mask);

% Shift-invert about ~0 to get the eigenvalues of smallest magnitude
[vecs, vals] = eigs(L_mask, n_modes, eps);

% Positive eigenvalues, sorted from smallest (longest wavelength)
[eigenvalues, order] = sort(abs(diag(vals)));

eigenmodes = zeros(size(L, 1), n_modes);
eigenmodes(mask, :) = vecs(:, order);

end
