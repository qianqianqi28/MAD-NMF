clear all; close all; clc;
cd('D:\MAD-NMF\mathematics\AnalySize-master-modify\AnalySize-master');
restoredefaultpath
addpath(genpath('D:\MAD-NMF\mathematics\AnalySize-master-modify\AnalySize-master'))
rng(42); % Set seed for reproducibility
%% Parameters
R = 100;               % Number of simulated datasets
n_specimens = 99;          % Number of specimens
min_abundance = 0.13;  % Minimum abundance (13%)
max_abundance = 0.87;  % Maximum abundance (87%)
sigma_noise = 0.01; 
% Grain size vector
T = readtable('D:\MAD-NMF\mathematics\AnalySize-master-modify\AnalySize-master\Example_Data\Example_Data_2.xlsx','Sheet','True_Data');
grain_size = T{:,1};
n_grainsize = size(grain_size,1);
collabel =  string(grain_size);
%% Define Lognormal Distributions for Sources
% Source 1
% Parameters for Source 1
sigma1 = 0.55;
mu1 = 2 + sigma1^2;  

% Parameters for Source 2
sigma2 = 1;
mu2 = 6+sigma2^2;

% Calculate lognormal probability density functions
source1 = (1 ./ (grain_size * sigma1 * sqrt(2 * pi))) .* ...
          exp(-((log(grain_size) - mu1).^2) / (2 * sigma1^2));
source1 = source1/sum(source1);
source2 = (1 ./ (grain_size * sigma2 * sqrt(2 * pi))) .* ...
          exp(-((log(grain_size) - mu2).^2) / (2 * sigma2^2));
source2 = source2/sum(source2);
endmember_matrix = NaN(2, length(source1));
endmember_matrix(1, :) = source1;
endmember_matrix(2, :) = source2;

%% Initialize arrays for 100 simulated datasets

P_all = NaN(n_specimens, n_grainsize, R);
P_noisy_all = NaN(n_specimens, n_grainsize, R);
A_all = NaN(n_specimens, 2, R);

%% Generate True Abundances
for r = 1:R
    % Initialize abundance matrix
    abundance_matrix = NaN(n_specimens, 2);
    % Generate random abundances for Source 1 in range [0.13, 0.87]
    source1_abundance = min_abundance + (max_abundance - min_abundance) * rand(n_specimens, 1);
    % Set abundances for Source 2 as 1 - Source 1 abundance
    source2_abundance = 1 - source1_abundance;
    
    % Combine into abundance matrix
    [~, sortIndex] = sort(source1_abundance, "descend");
    
    abundance_matrix(:, 1) = source1_abundance(sortIndex);
    abundance_matrix(:, 2) = source2_abundance(sortIndex);
    
    % Generate Mixed Distributions for Each Specimen
    twodata = abundance_matrix * endmember_matrix;
   
    % add noise
    noise_factor = 1 + sigma_noise*randn(n_specimens, length(grain_size));
    noisy_samples = twodata .* noise_factor;
    
    % Avoid negative values
    noisy_samples(noisy_samples < 0) = 0;
    % Renormalise to 100% per sample
    noisytwodata = noisy_samples ./ sum(noisy_samples,2);

    % Store true abundances and simulated data
    A_all(:,:,r) = abundance_matrix;
    P_all(:,:,r) = twodata;
    % Store noisy data
    P_noisy_all(:,:,r) = noisytwodata;
end

save('twodata_noisefree_100.mat', ...
    'P_all', 'A_all', 'endmember_matrix', ...
    'grain_size', 'collabel', 'R');

save('twodata_noisy_100.mat', ...
    'P_noisy_all', 'A_all', 'endmember_matrix', ...
    'grain_size', 'collabel', 'sigma_noise', 'R');