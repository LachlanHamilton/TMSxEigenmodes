function L = create_laplacian_from_mesh(mesh)
%CREATE_LAPLACIAN_FROM_MESH  Graph Laplacian of a triangular surface mesh.
%
%   L = create_laplacian_from_mesh(mesh)
%
% Every edge of the mesh connects two vertices i and j with weight
% 1/d_ij^2, where d_ij is the edge length. Each edge is counted ONCE, even
% though it is shared by two triangles. This is a finite-difference
% approximation of the Laplace-Beltrami operator, up to a factor that
% depends on the local mesh geometry.
%
% NOTE: counting each edge once matches the eigenvalues used in the paper.
% Counting shared edges once per triangle (i.e. summing duplicates in
% sparse()) gives identical eigenmodes but doubles every eigenvalue, which
% changes the simulation through the r^2*lambda term.
%
% Rows sum to zero (conservation of flow): L = W - diag(sum(W,2)).
% L is negative semi-definite, so its eigenvalues are <= 0.
%
% Input:
%   mesh - struct with .Vertices [V x 3] (mm) and .Faces [F x 3]
% Output:
%   L    - [V x V] sparse, symmetric Laplacian (units mm^-2)
%
% Lachlan HW Hamilton, QIMRB 2024
% (vectorised; matches the pre-June-2026 per-face loop used for the paper)

vertices = double(mesh.Vertices);
faces = mesh.Faces;
n_vert = size(vertices, 1);

% All 6 directed edges of each triangle
pairs = [1 2; 1 3; 2 1; 2 3; 3 1; 3 2];
v1 = faces(:, pairs(:, 1));
v2 = faces(:, pairs(:, 2));

% Keep each directed edge once (sparse() would otherwise sum duplicates)
edges = unique([v1(:), v2(:)], 'rows');
v1 = edges(:, 1);
v2 = edges(:, 2);

dist_sq = sum((vertices(v1, :) - vertices(v2, :)).^2, 2);

W = sparse(v1, v2, 1 ./ dist_sq, n_vert, n_vert);

L = W - spdiags(sum(W, 2), 0, n_vert, n_vert);

end
