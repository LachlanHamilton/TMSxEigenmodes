function surf = load_surface(cfg)
%LOAD_SURFACE  Load the left-hemisphere fs_LR surface and its cortex mask.
%
%   surf = load_surface(cfg)
%
% Output struct fields:
%   mesh        - .Vertices [V x 3] (mm), .Faces [F x 3]; V = 32492
%   cortex_mask - [V x 1] logical, true on cortex, false on medial wall
%
% Lachlan HW Hamilton, QIMRB 2024

arrays = read_gifti(cfg.surface_file);
intents = {arrays.intent};
surf.mesh.Vertices = arrays(strcmp(intents, 'NIFTI_INTENT_POINTSET')).data;
surf.mesh.Faces = arrays(strcmp(intents, 'NIFTI_INTENT_TRIANGLE')).data + 1; % 0-based -> 1-based
surf.cortex_mask = load(cfg.mask_file) == 1;

end
