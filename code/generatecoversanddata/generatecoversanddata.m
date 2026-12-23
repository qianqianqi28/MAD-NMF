clear; close all; clc;
cd('D:\MAD-NMF\mathematics\AnalySize-master-modify\AnalySize-master');
restoredefaultpath
addpath(genpath('D:\MAD-NMF\mathematics\AnalySize-master-modify\AnalySize-master'))
rng(42);
colnames = [0.24 0.29 0.35 0.41 0.49 0.58 0.69 0.82 0.98 1.2 1.4 1.6 2 2.3 2.8 ...
     3.3 3.9 4.7 5.5 6.6 7.8 9.3 11.1 13.1 15.6 18.6 22.1 26.3 31.3 37.2 ...
     44.2 52.6 62.5 74.3 88.4 105 125 149 177 210 250 297 354 420 500 ...
     595 707 841 1000 1189 1414 1681 2000];
basis_temp = readtable('Appendix B test datasets.xlsx', 'Sheet', 'Coversand EMs');
endmember_matrix = table2array(basis_temp(1:end, 2:5));
endmember_matrix = endmember_matrix ./ sum(endmember_matrix, 1);
endmember_matrix = endmember_matrix';
nBins = size(endmember_matrix,2);
nEM   = 4;
sigma_noise = 0.01;
n_specimens = 200;
n_grainsize = nBins;
R = 100;
% ---- Generate the coversand dataset (noise‑free) --------------------
min_abundance = 0.08;
max_abundance = 0.49;


collabel =  string(colnames);
colnames = 1:length(log(colnames));
%% Initialize arrays for 100 simulated datasets

P_all = NaN(n_specimens, n_grainsize, R);
P_noisy_all = NaN(n_specimens, n_grainsize, R);
A_all = NaN(n_specimens, 4, R);

%% Generate True Abundances
for r = 1:R
    % Generate random matrix in [min_abundance, max_abundance]
    abundance_matrix = constrained_composition(n_specimens, nEM, min_abundance, max_abundance);
    abundance_matrix = abundance_matrix ./ sum(abundance_matrix, 2);
    
    % sum(abundance_matrix, 2)
    coversanddata = abundance_matrix * endmember_matrix;   % size n_specimens x nBins
   
    % add noise
    noise_factor = 1 + sigma_noise*randn(n_specimens, nBins);
    % noise_factor = 1 + 0.1*randn(n_specimens, nBins);
    noisy_samples = coversanddata .* noise_factor;
    
    % Avoid negative values
    noisy_samples(noisy_samples < 0) = 0;
    % Renormalise to 100% per sample
    noisycoversanddata = noisy_samples ./ sum(noisy_samples,2);

    % Store true abundances and simulated data
    A_all(:,:,r) = abundance_matrix;
    P_all(:,:,r) = coversanddata;
    % Store noisy data
    P_noisy_all(:,:,r) = noisycoversanddata;
end

save('coversanddata_noisefree_100.mat', ...
    'P_all', 'A_all', 'endmember_matrix', ...
    'colnames', 'collabel', 'R');

save('coversanddata_noisy_100.mat', ...
    'P_noisy_all', 'A_all', 'endmember_matrix', ...
    'colnames', 'collabel', 'sigma_noise', 'R');