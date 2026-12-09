function map = gaussian_pulse_3D(vertices, amplitude, centre, width)
%GAUSSIAN_PULSE_3D  3D Gaussian evaluated at each vertex of a surface.
%
%   map = gaussian_pulse_3D(vertices, amplitude, centre, width)
%
% A simple model of the cortical area excited by a TMS pulse:
%   map(r) = amplitude * exp(-|r - centre|^2 / (2 width^2))
% The centre is a point in 3D (it need not lie on the surface), so the
% Gaussian is evaluated using straight-line, not geodesic, distance.
%
% Inputs:
%   vertices  - [V x 3] vertex coordinates (mm)
%   amplitude - peak amplitude
%   centre    - [1 x 3] Gaussian centre (mm)
%   width     - Gaussian standard deviation (mm)
% Output:
%   map       - [V x 1]
%
% Lachlan HW Hamilton, QIMRB 2024

r_squared = sum((vertices - centre(:).').^2, 2);
map = amplitude .* exp(-r_squared ./ (2 * width.^2));

end
