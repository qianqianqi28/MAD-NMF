clear all; close all; clc;
cd('D:\MAD-NMF\mathematics\AnalySize-master-modify\AnalySize-master');
restoredefaultpath
addpath(genpath('D:\MAD-NMF\mathematics\AnalySize-master-modify\AnalySize-master'))
rng(42); % Set seed for reproducibility
%% Parameters
n_specimens = 99;          % Number of specimens
min_abundance = 0.13;  % Minimum abundance (13%)
max_abundance = 0.87;  % Maximum abundance (87%)
% Grain size vector
T = readtable('D:\MAD-NMF\mathematics\AnalySize-master-modify\AnalySize-master\Example_Data\Example_Data_2.xlsx','Sheet','True_Data');
grain_size = T{:,1};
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

%% Generate True Abundances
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

%% Generate Mixed Distributions for Each Specimen
mixed_distributions = abundance_matrix * endmember_matrix;

X = mixed_distributions;

% filename = 'D:\MAD-NMF\mathematics\BasEMMA-master\BasEMMA-master\twoendmemberBasEMMA.xlsm';
% sheetname = 'twoendmember';
% 
% % Write strings in the first row
% writecell(cellstr(collabel(:)'), filename, ...
%     'Sheet', sheetname, 'Range', 'A1');
% 
% % Write the numeric matrix starting from the second row
% writematrix(X, filename, ...
%     'Sheet', sheetname, 'Range', 'A2');

MaxIter = 1000;
Reps = 1;

r = 2; 
%% FIGURES
figure('Position', [100, 100, 800, 800]);
set(gcf, 'PaperSize', [21.0 21.0]); 
set(gcf, 'PaperPosition', [0 0 21.0 21.0]);
plot(1:length(grain_size), endmember_matrix(1, :), 'b', 'LineWidth', 3)  
hold on
plot(1:length(grain_size), endmember_matrix(2, :), 'r', 'LineWidth', 3)  
xticks(1:3:length(grain_size));
xticklabels(collabel(1:3:end));
xlabel('Grain size', 'FontSize', 26, 'FontWeight', 'bold');
ylabel('Volume content', 'FontSize', 26, 'FontWeight', 'bold');
legend('True EM 1', 'True EM 2', 'FontSize', 16)
exportgraphics(gcf,'plots/twodatatrueems.pdf','ContentType','vector');