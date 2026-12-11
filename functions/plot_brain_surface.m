function h = plot_brain_surface(mesh, values, view_name, clim_max)
%PLOT_BRAIN_SURFACE  Plot a scalar map on the left-hemisphere surface.
%
%   h = plot_brain_surface(mesh, values, view_name, clim_max)
%
% Plots into the current axes.
%
% Inputs:
%   mesh      - struct with .Vertices [V x 3] and .Faces [F x 3]
%   values    - [V x 1] value at each vertex
%   view_name - 'lateral' or 'medial' (left hemisphere)
%   clim_max  - colour limit; the colour axis is [-clim_max, clim_max].
%               Default: max(abs(values)).
% Output:
%   h         - handle to the patch object

% Written by Claude Code (Opus 5.5) 2026.

if nargin < 4 || isempty(clim_max); clim_max = max(abs(values(:))); end

h = trisurf(mesh.Faces, mesh.Vertices(:,1), mesh.Vertices(:,2), ...
    mesh.Vertices(:,3), double(values(:)));

switch view_name
    case 'lateral'; view(-90, 0);
    case 'medial';  view(90, 0);
    otherwise; error('plot_brain_surface:view', 'View must be ''lateral'' or ''medial''.');
end

daspect([1 1 1]);
axis tight off;

colormap(gca, diverging_colormap());
if clim_max > 0
    set(gca, 'CLim', [-clim_max, clim_max]);
end

shading interp;
lighting gouraud;
material dull;
% Single dim headlight so the colours are not washed out
delete(findall(gca, 'Type', 'Light'));
lt = camlight('headlight', 'infinite');
lt.Color = [0.75 0.75 0.75];

end
