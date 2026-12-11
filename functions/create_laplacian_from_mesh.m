%%  L = create_laplacian(mesh,method)

% This script will convert a triangular mesh of N vertices into an N-by-N
% Laplacian matrix.

% Input: 
% mesh       - mesh consisting of mesh.Vertices [Nx3] describing where 
%              vertices are in space, and mesh.Faces [3xM] describing which 
%              vertices are joined.
% method     - metric for connecting the vertices. 'geometric' is default. 


% Output: 
% L          - the Laplacian, NxN symmetrical and with conservation of flow

% Lachlan HW Hamilton, QIMRB 2024



function L = create_laplacian_from_mesh(mesh,method)

if exist('method','var') ~= 1
    method = "geometric";
end



vertices = mesh.Vertices ;   % convert to mm if desired
faces = mesh.Faces;
Nx = size(vertices,1);
Nf = size(faces,1);
% L = sparse(zeros(size(vertices,1)));
% Spatial connections are via the faces, dx is distance between vertices
Ne = 6*Nf; % Total number of edges; shared edges detract, but will be 

v1 = zeros(1,Ne); % Store vertex location
v2 = zeros(1,Ne);
val_dx = zeros(1,Ne); % Store value of dx

c=1; % Count each connection
for ii = 1:Nf
    these_edges = faces(ii,:);
    for i1 = 1:3
        for i2 = 1:3
            if i1 ~= i2
                dx = sqrt(sum((vertices(these_edges(i1),:) - vertices(these_edges(i2),:)).^2));
                v1(c) = these_edges(i1);
                v2(c) = these_edges(i2);
                val_dx(c) = 1./dx.^2;
                c= c+1;
                % L(these_edges(i1),these_edges(i2)) = 1./dx.^2;
            end
        end
    end
end 
c = c-1; % remove last step
v1 = v1(1:c); v2 = v2(1:c); val_dx= val_dx(1:c); % Remove unused

% L = sparse(v1,v2,val_dx,Nx,Nx);
% L = L+L'; % add both sides

[E, ia] = unique([v1(:) v2(:)], 'rows');      % each directed edge once
L = sparse(E(:,1), E(:,2), val_dx(ia), Nx, Nx);
    

% Conservation of flow i.e. L will be whole
% L(eye(size(L))==1) = 0;
% L = L - spdiags(L,0,Nx,Nx);
L = L - spdiags(sum(L,2),0,Nx,Nx);

% L(eye(size(L))==1) = -sum(L);

end