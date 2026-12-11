function [mode_activity, sim_activity] = cortex_model_w_thalamus(eig_vec, eig_val, data_history, param, sim_method)
% model_neural_waves.m      model_waves_initial_conditions(eigenmodes, eigenvalues, squeeze(this_data(id_loc,:,maxt(id_loc):end), param, method);
%
% Simulate neural waves on a surface using eigenmodes.
%
% Inputs: eig_vec       : eigenvectors (eigenmodes) [V x num_modes]
%                         V = number of vertices
%                         num_modes = number of modes
%         eig_val       : eigenvalues [num_modes x 1]
%         history       : spatiotemporal data of past (initial cond) [V x T]
%                         T = number of time points
%         param         : model parameters (struct)
%         param.method  : method for calculating the activity (string)
%                         ODE = via solving ODEs
%                         Fourier = via solving Fourier transform
%
% Outputs: mode_activity : simulated mode activity [num_modes x T]
%          sim_activity  : simulated wave activity [V x T]
%
% Original: James Pang, Monash University, 2022
% Modified by: Lachlan Hamilton, QIMRB, 2024

if nargin<5
    sim_method = 'ODE';
end

if ~isfield(param,'G_local')
    param.G_local = 0;
end

num_modes = size(eig_vec,2);

% mode decomposition of external input
mode_history = calc_eigendecomposition(data_history, eig_vec, 'matrix');

if sim_method ==  "ODE"

    mode_deriv_history = diff(mode_history,1,2); % Get derivative
    mode_deriv_history = [zeros(1,size(mode_history,1))', mode_deriv_history]; % Pad 0% Pad 0
    % Need usints and scale
    mode_deriv_history = mode_deriv_history./param.tstep;
    % make smooth

    % initialize simulated activity vector
    sim_activity = zeros(num_modes, size(param.T,2));

    for mode_ind = 1:num_modes
        lambda = eig_val(mode_ind);
        data_history = [mode_history(mode_ind,:); mode_deriv_history(mode_ind,:)];
        %     times_past = 0:-1:(-size(data_history,2)+1);
        times_past = (-size(data_history,2)+1):0;
        %     solution = dde23(@(t,y,Z)wave_DDE_history(t,y,Z,param,lambda),param.Tau,history_sol,param.tspan);
        solution = dde23(@(t,y,Z)wave_DDE_history(t,y,Z,param,lambda),param.Tau,@(t)interp_history(data_history,times_past,t),param.tspan);

        interp_soln = deval(solution,param.T);
        sim_activity(mode_ind,:) = interp_soln(1,:); % Get the amplitude
    end

elseif sim_method == "Fourier" 
        
    % append time vector with negative values to have a zero center
    T_append = [-param.tmax:param.tstep:param.tmax];

    % times_past = (-size(data_history,2)+1):0;
    % times_past = times_past.*(param.tstep);
    % T_append = [times_past(1:end-1),0:param.tstep:param.tmax];
    
    Nt = length(T_append);
    t0_ind = dsearchn(T_append', 0);

    % append external input coefficients for negative time values
    ext_input_coeffs = zeros(num_modes, Nt);
    history_times = (t0_ind-size(mode_history,2)+1):t0_ind;
    history_times = history_times - 1;
    ext_input_coeffs(:,history_times) = mode_history;

    % initialize simulated activity vector
    sim_activity = zeros(num_modes, size(ext_input_coeffs,2));

    for mode_ind = 1:num_modes
        mode_history = ext_input_coeffs(mode_ind,:);
        lambda = eig_val(mode_ind);
    
            yout = wave_Fourier_thalamus(mode_history, lambda, T_append, param);         
            sim_activity(mode_ind,:) = yout;
    end
  

    sim_activity = sim_activity(:,t0_ind:end);
    
elseif sim_method == "Impulse"  

    % include a the pulse at t = 0
    T = param.T;
    
    Nt = length(T);
    t0_ind = dsearchn( T', 0);
    
    % Create history, even if only using single point
    history_times = (t0_ind-size(mode_history,2)+1):t0_ind;
    ext_input_coeffs = mode_history;

    % initialize simulated activity vector
    sim_activity = zeros(num_modes, numel(T));

 for mode_ind = 1:num_modes

        impulse_coeff = ext_input_coeffs(mode_ind,:);

        lambda = eig_val(mode_ind);
         % Get the single coefficient as the maximum of this mode's history
         [~,id_maxt] = max(abs(impulse_coeff));
         mode_coeff =  impulse_coeff(id_maxt);
         yout = wave_Fourier_impulse(mode_coeff, lambda, T, param);

         sim_activity(mode_ind,:) = yout;
    end

    sim_activity = sim_activity(:,t0_ind:end);


end

mode_activity = sim_activity;

% combine mode time series with mode spatial map
sim_activity = eig_vec*sim_activity;
% sim_activity = (eig_val.^2)'.*eig_vec*sim_activity;


end

function out = wave_DDE_history(t, y, Z,param,lambda)
% function out = wave_DDE_history(t, y, Z, lambda, param)
% Calculate the temporal activity of one mode via solving a DDE with
% history as the past
%
% Inputs: t          : time variable
%         y          : activity variable
%         mode_coeff : coefficient of the mode [1 x T]
%         lambda     : eigenvalue of the mode (float)
%         param      : model parameters (struct)
%
% Output: out        : activity and its first-order derivative [2 x 1]

% Original: James Pang, Monash University, 2022
% Modified by Lachlan Hamilton, QIMBR 2024

out = zeros(1,2);
out(1) = y(2);
% out(2) = param.gamma_s^2*(- (2/param.gamma_s)*(y(2)) - y(1)*(1 + param.rs^2*lambda) + param.G*Z(1));
out(2) = -2*param.gamma_s*y(2) - (1-param.G_local).*param.gamma_s.^2*y(1) - (param.rs^2*param.gamma_s^2)*lambda*y(1) +param.gamma_s^2*param.G*Z(1);
out = out';
end


function out = wave_Fourier_thalamus(mode_history, lambda, T, param)

% Calculate the temporal activity of one mode via Fourier transform.
%
% Inputs: mode_history : history of the mode [1 x T]
%         lambda       : eigenvalue of the mode (float)
%         T            : time vector with zero center [1 x T]
%         param        : model parameters (struct)
%
% Output: out          : activity [1 x T]
%
% Original: James Pang, Monash University, 2022
% Modified: Lachlan HW Hamilton, QIMR, 2024


% NOTE: uses Fourier convention of F{y(t)} = int exp(i*w*t) y(t) dt = Y(w)
% F{d/dt y(t)} = -i*w*Y(w)
% F{y(t-tau)} = exp(i*w*Tau)*Y(w)

Nt = length(T);
Nw = Nt;
wsamp = 1/mean(param.tstep)*2*pi;
jvec = 0:Nw-1;
w = (wsamp)*1/Nw*(jvec - Nw/2);

% mode_coeff_fft = ctfft(mode_coeff, param.T);
mode_coeff_fft = coord2freq_1D(mode_history, w);

% Find response to input frequencies

Aw =  param.gamma_s^2./ ...
    (- w.^2 ...
    - i*2*param.gamma_s.*w ...
    + param.gamma_s^2 ...
    +param.rs^2*param.gamma_s^2*lambda ...
    -param.gamma_s^2*param.G_local...
    - param.gamma_s^2.*param.G.*exp(i.*w*param.Tau)...
    );

out_fft = mode_coeff_fft.*Aw;

% out_fft = max(mode_history).*Aw;

% out_fft = param.gamma_s^2*mode_coeff_fft./;
% calculate inverse Fourier transform
out = real(freq2coord_1D(out_fft, w));

end

function out = wave_Fourier_impulse(mode_coeff, lambda, T, param)
% Calculate the temporal activity of one mode via Fourier transform.
% Assume impulse response, giving white-noise frequency input
%
% Inputs: mode_coeff : coefficient of the mode [1 x 1]
%         lambda     : eigenvalue of the mode (float)
%         T          : time vector with zero center [1 x T]
%         param      : model parameters (struct)
%
% Output: out        : activity [1 x T]
%
% Original: James Pang, Monash University, 2022
% Modified: Lachlan HW Hamilton, QIMR, 2024

% NOTE: uses Fourier convention of F{y(t)} = int exp(-i*w*t) y(t) dt = Y(w)
% F{d/dt y(t)} = i*w*Y(w)
% F{y(t-tau)} = exp(-i*w*Tau)*Y(w)

% Pad time increase to double the length
% T_fft = [-flip(T),T(2:end)];
T_fft = T;
T_fft = 0:param.tstep:(param.tmax*2);

Nt = length(T_fft);
Nw = Nt;

% Create the same w vector as output by fft
wsamp = 1/mean(param.tstep);
jvec = 0:Nw-1;
w = 2*pi*wsamp/Nw*(jvec);


% Find impulse response
Aw =  param.gamma_s^2./ ...
    (- w.^2 ...
    - i*2*param.gamma_s.*w ...
    + param.gamma_s^2 ...
    +param.rs^2*param.gamma_s^2*lambda ...
    -param.gamma_s^2*param.G_local...
    - param.gamma_s^2.*param.G.*exp(i.*w*param.Tau)...
    );

out_fft = mode_coeff.*Aw;

% out_fft = param.gamma_s^2*mode_coeff_fft./;
% calculate inverse Fourier transform
out = real(freq2coord_1D(out_fft, w));

end



function this_history = interp_history(data,times,t)
% function history = interp_history(data,times,t)
% Output interpolated history for any scalar t that approximates the
% data and its derivative at that time t.
%
% Inputs: data      : vector of data and derivative before sim [2 x T]
%         times     : time points of this data [1xT]
%         t         : input time 't' to get history; will be handle
%
% Output: history   : history and its first-order derivative [2 x 1]

% Lachlan Hamilton, QIMBR 2024

% If t is before the data, set to 0
if t<min(times)
    this_history = [0,0];
    % If t is in the data, interpolate and get value
elseif t<=max(times)
    this_history = interp1(times,data',t)';
    % If t is after the data, error
else
    error('Time is after the input history!')
end

end


