%%  [ZZ, order, rec, weights, W,Dict,time_modes,mode_ts] = spacetime_decomp_omp_input_freqs(data,spatial_modes,N_components,freqs,decays)

% Signal decomposition in space and time simultaneously using orthogonal
% matching pursuit. uses a greedy algorithm to find the best fitting
% 'atoms' to the data, where atoms are the input spatial eigenmodes
% combined with a basis set of dampened waves in time (similar to Prony's
% method). 

% Input: 
% data          - Data to decompose; [VxT]
% modes         - Set of spatial modes to decompose with [VxN]
% N_components  - Maximum number ofmodes to use in the 
% freqs         - Frequencies to fit to cos(2*pi*freqs(ii)*t)
% decays        - Decays to fit to exp(-decay(ii)*t)

% Output: 
% ZZ            - Signal reconstructed with N_components
% order         - Index of atoms used 
% rec           - Reconstruction accuracy vs. number of atoms
% gam           - Weights per atom
% Dict          - Dictionary of atoms

% Reconstruction goes like: Dict(order)*gam = ZZ;

% ZZ is the reconstructed, flattened, signal
% order is the index of dictionary elements used to reconstruct
% rec is the reconstruction accuracy as more and more elements are used
% gam is the weights so dictionary(order)*gam = ZZ give or take- 

% Nathan Stevenson, QIMRB 2024
% Modified by Lachlan Hamilton, QIMB, 2024

%%

function [ZZ, order, rec, weights, W,Dict,time_modes,mode_ts] = spacetime_decomp_omp_input_freqs(data,spatial_modes,N_components,freqs,decays,verbose)
    

% OMP is slow so
% experiments will be required on 
% 1) spatial subsampling (targeted would be% good), also consider 
% downsampling in time as well 
%  2) cost function (global mean, maximum, percentiles), reshape before
% estimation 
% 3) real or imaginary

% Make own basis, exponential decays different frequencies.

if nargin < 6
    verbose = 0;
end

T = size(data,2); % Number of timepoints
V = size(data,1); % Number of vertices

n = 0:T-1; % length in sample, n is a time vector for exponential decays 

N_times = numel(freqs)*numel(decays); % number of frequencies to construct impulse
N_modes = size(spatial_modes,2); % number of modes, changes as you see fit but try to keep as small as possible initially


Dict = zeros(N_times*N_modes, V*T); % The dictionary
c1 = 1; 
% GENERATE MY DICTIONARY FOR OMP (basis functions for decomposition)
time_modes = zeros(N_times,T);
ii = 1;
for id_decay = 1:numel(decays) % time loop: decays
    for id_freq = 1:numel(freqs) % time loop: freqs        
        fBasis2 = exp(-decays(id_decay)*n).*cos(2*pi*freqs(id_freq).*n/T); % sinusoid of frequency 2 pi k/N
        time_modes(ii,:) = fBasis2;
        for jj = 1:N_modes % space/mode loop
            X2 = spatial_modes(:,jj)*fBasis2; % convert exponential decay onto brain space
            % flatten so just put all verticies one after another
            Dict(c1,:) = reshape(X2', 1,prod(size(X2)))./norm(reshape(X2', 1,prod(size(X2))));
            c1 = c1+1;
        end
        ii = ii+1;
    end
end
% This just generates some indicies so I can link frequency and mode later
% on
modes_time_index = zeros(N_times*N_modes,1); % time 
modes_space_index = modes_time_index; % space
c1 =1; 
for ii = 1:N_times
    for jj = 1:N_modes 
        modes_time_index(c1) = ii; 
        modes_space_index(c1) = jj; 
        c1 = c1+1; 
    end
end
% flatten data as well
dta = reshape(data', 1, prod(size(data)));

Dict = hilbert(Dict'); % so this is the dictionary/basis function set
Dict = single(Dict); 

% Do decomposition on complex dictionary
[ZZ, order, rec, weights,W] = omp(dta, Dict , N_components,verbose); % Method of signal representation
% format of omp(data, dictionary, number of elements to reconstruct to)
% ZZ is the reconstructed, flattened, signal
% order is the index of dictionary elements used to reconstruct
% rec is the reconstruction accuracy as more and more elements are used
% weights is the amount of signal weights so dictionary(order)*weights~=ZZ 

% lets look at time and space aspects here
% TIME
val1 = modes_time_index(order); val2 = weights;
b1 = zeros(1,N_times);
for ii = 1:N_times
    r1 = find(val1 == ii);
    if ~isempty(length(r1))
        b1(ii) = length(r1).*sum(abs(val2(r1)));
    end
end
% bar(b1) % which frequencies are most used in the decompostion (ranked by gam)

% SPACE
val1 = modes_space_index(order); val2 = weights;
b2 = zeros(1,N_modes);
for ii = 1:N_modes
    r1 = find(val1 == ii);
    if ~isempty(length(r1))
        b2(ii) = length(r1).*sum(abs(val2(r1)));
    end
end
% bar(b2) % which modes are most used in the decomposition (ranked by gam)


% Let's evaluate what the fitted modes look like at least in the time/space
% head domain before going backwards
% NEW MODES
val1 = modes_space_index(order); val2 = weights;
nmodes = zeros(N_modes,length(ZZ));
for ii = 1:N_modes
    r1 = find(val1 == ii);
    if ~isempty(length(r1))
        c = Dict(:,order(r1))*val2(r1); % this just combines frequencies at each mode
        nmodes(ii,:) = 2*real(c.');
    end
end

%% Decomp nmodes by each mode

% Mode time-series
weights = weights;
mode_ts = zeros(N_modes,T);
comp_time_modes = hilbert(time_modes);
for ii = 1:N_modes
    r1 = find(modes_space_index(order) == ii); % Find used spatial modes\   
    if ~isempty(length(r1))
        % Get set of temporal modes used here        
        used_time_modes = modes_time_index(r1);        
        c = time_modes(used_time_modes,:)'*weights(r1); % this just combines frequencies at each mode
        mode_ts(ii,:) = 2*real(c.');
    end
end


end