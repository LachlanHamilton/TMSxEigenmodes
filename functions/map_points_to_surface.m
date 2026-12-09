function data_surf = map_points_to_surface(points_mm, values, surf, sigma_mm)
%MAP_POINTS_TO_SURFACE  Map values at 3D points onto the surface (Gaussian kernel).
%
%   data_surf = map_points_to_surface(points_mm, values, surf, sigma_mm)
%
% The method used in the paper to move source-reconstructed EEG (on SPM's
% 3004-vertex template cortical mesh, in MNI space) onto the fs_LR 32k
% surface. Each surface vertex receives a Gaussian-weighted sum of the
% values at all source points:
%
%   data_surf(v, :) = sum_p  N(|x_v - x_p|; sigma) * values(p, :)
%   with N(d; sigma) = exp(-d^2 / (2 sigma^2)) / (sigma sqrt(2 pi))
%
% The points must be in the same coordinate space as the surface (the
% fs_LR group surface is in MNI space, in mm), and should be from the
% LEFT hemisphere only. The overall scale depends on sigma and the point
% density, which does not matter for the mode decomposition or OMP
% (both are linear).
%
% Inputs:
%   points_mm - [P x 3] source point coordinates [mm]
%   values    - [P x T] values at each point and time
%   surf      - surface struct from load_surface.m
%   sigma_mm  - Gaussian width (s.d.) [mm]; the paper used 5 mm
% Output:
%   data_surf - [32492 x T], zero on the medial wall
%
% Lachlan HW Hamilton, QIMRB 2024

V = surf.mesh.Vertices;
n_vert = size(V, 1);
data_surf = zeros(n_vert, size(values, 2));

% Work in blocks of vertices to limit memory
block = 2000;
for i0 = 1:block:n_vert
    idx = i0:min(i0 + block - 1, n_vert);
    d2 = sum(V(idx, :).^2, 2) + sum(points_mm.^2, 2).' - 2 * V(idx, :) * points_mm.';
    kernel = exp(-max(d2, 0) / (2 * sigma_mm^2)) / (sigma_mm * sqrt(2*pi));
    data_surf(idx, :) = kernel * values;
end

data_surf(~surf.cortex_mask, :) = 0;

end
