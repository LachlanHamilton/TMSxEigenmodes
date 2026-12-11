%% map = tms_pulse(mesh,tms_amp,id_tms_loc,width,tms_form)
% This script will generate a simulated TMS pulse for intitial conditions.

% Input: 
% mesh     - Struct with .Vertices [V x 3] and .Faces [F x 3]
% tms_amp  - Maximum amplitude of the pulse (1x1)
% r0       - Location of the TMS origin [1x3] in mesh co-ordinates
% width    - Spread of the TMS pulse (equivalent to Gaussian sigma_x)
% tms_form - Type of pulse to use. "gaussian" reproduces results. 


% Output: 
% map      - TMS pulse surface intensity [Vx1]
% Lachlan HW Hamilton, QIMRB 2025

function map = tms_pulse3D(mesh,tms_amp,r0,width,tms_form)

    % Find distance to source location r0 everywhere
    r_squared = sum((mesh.Vertices - r0).^2,2);
    
    % Create Gaussian/Ricker TMS pulse
    if tms_form == "gaussian"
        map = tms_amp.*exp(-r_squared./(2*width.^2));
    elseif tms_form == "ricker"
        map = tms_amp.*(1-r_squared./width.^2).*exp(-r_squared./(2.*width.^2));
    end
    map = map;

end
 