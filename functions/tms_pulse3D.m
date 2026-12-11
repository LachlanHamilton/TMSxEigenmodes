%% map = tms_pulse(mesh,tms_amp,id_tms_loc,width,tms_form)

function map = tms_pulse3D(mesh,tms_amp,r0,width,tms_form)
r_squared = sum((mesh.Vertices - r0).^2,2);
if tms_form == "gaussian"
    map = tms_amp.*exp(-r_squared./(2*width.^2));
elseif tms_form == "ricker"
    %         map = tms_amp.*2./sqrt(3*width*sqrt(pi)).*(1-r_squared./width.^2).*exp(-r_squared./(2.*width.^2));
    map = tms_amp.*(1-r_squared./width.^2).*exp(-r_squared./(2.*width.^2));
end
map = map;
end
 