function [fit_signal, order, unex_var, weights,W] = omp( signal, dictionary , N_atoms,verbose)
%Orthogonal Matching Pursuit with given complex dictionaries
% Inputs : - signal:     the n by 1 data
%          - dictionary: the dictionary n by m in which to decompose the signal
%          - N_atoms:    the maximum number of iterations
%          - verbose:    print updates every 10%

% Outputs : - fit_signal reconstructed signal, flattened
%           - order       set of selected atoms indexes (importance)
%           - unex_var    vector of achieved errors in dB
%           - weights     weights of the selected atoms; complex
%           - W           weight of the atom; real (abs of projection)


% Note: "weights" creates the reconstruction by combining with the complex
% dictionary, giving the singal as: 
% 2.*real(dictionary(:,used_atoms)*weights);
% phase can be considered through weight = a + ib; giving
% weight*exp(-gamma*t)*exp(-i*w*t)
%  = exp(-gamma*t) (a*cos(w*t)-b*sin(w*t) + i[a*sin(w*t)+b*cos(w*t)] )
% In phase is b = 0. 

% "W" is the measure of how much the atom that is being fit
% projects onto the current signal (the residual signal), and is found by:
% max(abs(projs)).
%-------------------- Initialization --------------------------------------

if exist('verbose')~=1
    verbose = 0;
end

R = signal;                             % The residual R^0 f
fit_signal = zeros(size(signal));       % Current approximation f_o
W = zeros(N_atoms,1);                   % Weights of selected atoms
order = zeros(N_atoms,1);               % Set of indexes of selected atoms
unex_var = zeros(N_atoms,1);            % vector of error values  

%--------------------------------------------------------------------------

% Main MP Loop: only max iteration number stopping criterion implemented
% here

unex_var = zeros(1, N_atoms);

if verbose == 1
    this_tic = tic;
end

% dict_select = zeros(size(dictionary,1),N_atoms); % Selected elements

for it=1:N_atoms
    
    %---- Step 1 : Selection Step -----------%
    projs = R*dictionary;              % projecting residual onto dictionary
    projs(order(order~=0)) = 0;
    [W(it), order(it)] = max(abs(projs));  % selecting atom as arg max 

    %---- Step 2 : Update Step -------------%
    % Orthogonal projection on the subspace spanned by all 
    % previously selected atoms
    % dict_select(:,it) = dictionary(:,order(it)); % This new element
    % weights = pinv(dict_select(:,1:it))*signal'; %
    weights = dictionary(:,order(1:it)) \ signal';
    % weights = pinv(dictionary(:,order(1:it)))*signal'; %
    % update approximant and residual
    c = dictionary(:,order(1:it))*weights;
    fit_signal = 2*real(c.');
    R = signal - fit_signal;
    
    % compute error in dB
    unex_var(it) = norm(R)/norm(signal)*100;
    
    % print % complete every 10%
    if verbose == 1
        if mod(it,N_atoms/10)==0
           disp([num2str(it/N_atoms*100),'% complete in ', num2str(round(toc(this_tic))) ,'s'])        
           this_tic = tic;
        end
    end

end

end

% ------ end of main Loop -----------------%
