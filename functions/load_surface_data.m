function [data, t] = load_surface_data(data_file, cortex_mask)
%LOAD_SURFACE_DATA  Load a time-series on the fs_LR 32k left hemisphere.
%
%   [data, t] = load_surface_data(data_file, cortex_mask)
%
% Accepted files:
%   .mat - a variable `data` [V x T] (or the only variable in the file),
%          and optionally `t` [1 x T], the time of each sample in seconds.
%   .gii - a GIFTI metric file (.func.gii / .shape.gii), e.g. from
%          wb_command -cifti-separate or -metric-resample. Either one
%          DataArray per time point or a single [V x T] DataArray.
%
% V can be 32492 (every vertex) or 29696 (cortex only, the CIFTI
% grayordinate ordering); the latter is expanded to 32492 with zeros on
% the medial wall. NaNs are set to zero, as is the medial wall.
%
% Outputs:
%   data - [32492 x T] double
%   t    - [1 x T] time [s] if given in the .mat file, otherwise []
%
% Lachlan HW Hamilton, QIMRB 2024

n_vert = numel(cortex_mask);
n_cortex = sum(cortex_mask);
t = [];

[~, ~, ext] = fileparts(data_file);
switch lower(ext)
    case '.mat'
        S = load(data_file);
        if isfield(S, 'data')
            data = S.data;
        else
            names = fieldnames(S);
            if numel(names) ~= 1
                error('load_surface_data:mat', ...
                    'The .mat file must contain a variable called `data` [V x T].');
            end
            data = S.(names{1});
        end
        if isfield(S, 't'); t = S.t(:).'; end
    case '.gii'
        arrays = read_gifti(data_file);
        is_data = ~ismember({arrays.intent}, {'NIFTI_INTENT_POINTSET', 'NIFTI_INTENT_TRIANGLE'});
        data = [arrays(is_data).data];
    otherwise
        error('load_surface_data:ext', 'Unsupported file type %s (use .mat or .gii).', ext);
end
data = double(data);

% Orientation: vertices along the rows
if ~ismember(size(data, 1), [n_vert, n_cortex]) && ismember(size(data, 2), [n_vert, n_cortex])
    data = data.';
end

switch size(data, 1)
    case n_vert
        % already on every vertex
    case n_cortex
        full = zeros(n_vert, size(data, 2));
        full(cortex_mask, :) = data;
        data = full;
    otherwise
        error('load_surface_data:size', ...
            ['Data has %d rows; expected %d (fs_LR 32k left hemisphere) or %d (cortex only).\n' ...
             'See "Analysing your own data" in README.md to map data onto this surface.'], ...
            size(data, 1), n_vert, n_cortex);
end

if any(isnan(data(:)))
    warning('load_surface_data:nan', 'Setting %d NaN values to zero.', nnz(isnan(data)));
    data(isnan(data)) = 0;
end
data(~cortex_mask, :) = 0;

if ~isempty(t) && numel(t) ~= size(data, 2)
    error('load_surface_data:t', 't has %d samples but data has %d.', numel(t), size(data, 2));
end

end
