%%  [eigenmodes,eigenvalues] = calculate_eigenmodes(L,N_modes,mask,do_grounded)

% This script will generate eigenmodes and eigenvalues for a Laplacian L.

% Input: 
% L        -  Laplacian, [NxN]
% N_modes  - Number of modes to calculate
% mask     - Logical array of vertices to use in calculation (exclude
%           medial) 
% do_grounded - boundary conditions for the calculation. 1 "grounds" end
%               points to a medial wall fixed at 0. 0 cuts medial entirely.
%               Note: affects reflections at boundary

% Output: 
% Eigenmodes          - Matrix of eigenmodes to the system L [N n N_modes] 
% Eigenvalues        - Vector of eigenvlaues [1 x N_modes] 

% Lachlan HW Hamilton, QIMRB 2024

function [eigenmodes,eigenvalues] = calculate_eigenmodes(L,N_modes,mask,do_grounded)

    if exist("mask")~=1
        mask = ones(1,size(L,1))==1;
    end

    if exist("do_grounded") ~= 1
        % Enforce Laplacian with boundary such that flow to mask is
        % maintained 
        do_grounded = 1;
    end    
    
    eigenmodes = zeros(size(L,1),N_modes);

    if do_grounded == 0
        % Remove diagonals, if they exist
        L = L - spdiags(diag(L),0,size(L,1),size(L,1));    
        
        L = L(mask,mask); % Remove regions outside the mask    

        % Fill with the Laplacian diagonal
        L = L + spdiags(-sum(L,2),0,size(L,1),size(L,1));      

    else
        L = L(mask,mask); % Remove regions outside the mask    

        % do_conserve_energy = 0;
        % 
        % if do_conserve_energy == 1
        %     % Boundary states will have sum(L) ~= 0
        %     id_edges = find(abs(sum(L))>eps);
        % 
        %     % Force a re-weighing of edges to preserve energy                  
        % 
        %     for ii = 1:numel(id_edges)
        %         id_edge = id_edges(ii);
        % 
        %         % Find value to scale up
        %         this_row = L(id_edge,:);
        % 
        %         % Separate diagonal from weights
        %         w = this_row(this_row>0); % weights
        %         d = this_row(this_row<0); % diagonal
        % 
        %         scale = -d/sum(w); % Scale up weights of row and column by this
        % 
        %         L(id_edge,:) =  L(id_edge,:).*scale;
        %         L(:,id_edge) = L(:,id_edge).*scale;
        %         L(id_edge,id_edge) = d; % Put diagonal back
        % 
        %     end
        % end        

    end
 
    [eigs_temp,eig_vals] = eigs(L,N_modes,eps); % Caclulate eigenmodes
    
    eigenvalues = eig_vals(eye(size(eig_vals))==1); % extract eigenvalues
    
    eigenmodes(mask,:) = eigs_temp; % place back into the full mesh

end


