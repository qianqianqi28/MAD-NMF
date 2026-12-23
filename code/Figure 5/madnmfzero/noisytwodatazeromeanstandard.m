clear all; close all; clc;
cd('D:\MAD-NMF\mathematics\AnalySize-master-modify\AnalySize-master');
restoredefaultpath
addpath(genpath('D:\MAD-NMF\mathematics\AnalySize-master-modify\AnalySize-master'))
rng(42); % Set seed for reproducibility
%% Parameters
load('twodata_noisy_100.mat');
n_specimens = 99;          % Number of specimens
min_abundance = 0.13;  % Minimum abundance (13%)
max_abundance = 0.87;  % Maximum abundance (87%)
[K, n] = size(endmember_matrix);
CK = eye(K) - ones(K)/K;
Cn = eye(n) - ones(n)/n;
% Grain size vector

colnames = 1:length(grain_size);

%%
sample_num = 50;
lambda = 0; 
alpha = 5;
r = 2; 
angles_class_mean_zero = NaN(length(lambda), sample_num);
angles_sample_mean_zero = NaN(length(lambda), sample_num);
dis_zero = NaN(length(lambda), sample_num);
class_zero = NaN(length(lambda), 2);
sample_zero = NaN(length(lambda), 2);
distance_zero = NaN(length(lambda), 2);
MaxIter = 1000;


A_all_estimated = NaN(n_specimens, r, sample_num);
endmember_matrix_estimated = NaN(r, n, sample_num);
for i = 1:length(lambda)
        Regs = [alpha, lambda(i)];
    for j = 1:sample_num
        X = P_noisy_all(:,:,j+sample_num);
        abundance_matrix = A_all(:,:,j+sample_num);
        [S_zero, A_zero] = MAD_NMF_SimplexProj(X, r, MaxIter, Regs);
        S_zero = S_zero';
        A_zero = A_zero';
        [S_zero, A_zero] = matchCol(S_zero, endmember_matrix', A_zero);
        S_zero = S_zero';
        A_zero = A_zero';

        A_all_estimated(:, :, j) = A_zero;
        endmember_matrix_estimated(:, :, j) = S_zero;
        angles_class_zero = NaN(r, 1);
        angles_sample_zero = NaN(n_specimens, 1);
        
        for k = 1:r
            angles_class_zero(k) = spectral_angle(endmember_matrix(k,:)', S_zero(k,:)');
        end
        
        for k = 1:n_specimens
            angles_sample_zero(k) = spectral_angle(abundance_matrix(k, :)', A_zero(k, :)');
        end
    
        angles_class_mean_zero(i, j) = mean(angles_class_zero * 180/pi);
        
        angles_sample_mean_zero(i, j) = mean(angles_sample_zero * 180/pi);
        
        dis_zero(i, j) = norm(CK * S_zero, 'fro')^2; 

    end
 
    class_zero(i, :) = [mean(angles_class_mean_zero(i, :)), std(angles_class_mean_zero(i, :))];

    sample_zero(i, :) = [mean(angles_sample_mean_zero(i, :)), std(angles_sample_mean_zero(i, :))];

    distance_zero(i, :) = [mean(dis_zero(i, :)), std(dis_zero(i, :))];

end
save('noisytwodatazeromeanstandard.mat', 'alpha', 'lambda', 'angles_class_mean_zero', 'angles_sample_mean_zero', 'dis_zero')

%% Figures: Mean estimated end-members

S_mean = mean(endmember_matrix_estimated, 3);

figure('Position', [100, 100, 800, 800]);
set(gcf, 'PaperSize', [21.0 21.0]);
set(gcf, 'PaperPosition', [0 0 21.0 21.0]);

h1 = plot(colnames, endmember_matrix, 'k-+', 'LineWidth', 3);
hold on

h2 = plot(colnames, S_mean(1,:), 'b', 'LineWidth', 3);
h3 = plot(colnames, S_mean(2,:), 'r', 'LineWidth', 3);
legend([h1(1), h2, h3], ...
    {'True EMs', 'Esti. EM 1', 'Esti. EM 2'}, ...
    'Location', 'best', 'FontSize', 16);

xticks(1:3:length(grain_size));
xticklabels(collabel(1:3:end));

xlabel('Grain size', 'FontSize', 26, 'FontWeight', 'bold');
ylabel('Volume content', 'FontSize', 26, 'FontWeight', 'bold');

box on;
hold off;

exportgraphics(gcf, 'noisytwodatazeroems.pdf', ...
    'ContentType', 'vector');

%% Figures: Estimated abundances across 70 datasets

A_true = A_all(:,:,sample_num+1:100);
A_est  = A_all_estimated;

assert(isequal(size(A_true), size(A_est)), ...
    'True and estimated abundance arrays must have the same size.');

figure('Position', [100, 100, 800, 800]);
set(gcf, 'PaperSize', [21.0 21.0]);
set(gcf, 'PaperPosition', [0 0 21.0 21.0]);

h1 = plot([0 1], [0 1], 'k-', 'LineWidth', 2);
hold on

colors = {'b', 'r'};
h = gobjects(1,2);

for k = 1:2

    % Combine abundances across all 70 datasets
    x = reshape(A_true(:,k,:), [], 1);
    y = reshape(A_est(:,k,:), [], 1);

    h(k) = scatter(x, y, 15, colors{k}, 'filled', ...
        'MarkerFaceAlpha', 1, ...
        'MarkerEdgeAlpha', 1);

end

xlabel('True Abundances', ...
    'FontSize', 26, 'FontWeight', 'bold');

ylabel('Estimated Abundances', ...
    'FontSize', 26, 'FontWeight', 'bold');

legend([h1, h], ...
    {'1:1', 'Specimens: EM1', 'Specimens: EM2'}, ...
    'Location', 'northwest', 'FontSize', 16);

axis equal;
xlim([0 1]);
ylim([0 1]);

box on;
hold off;

exportgraphics(gcf, 'noisytwodatazeroabundances.pdf', ...
    'ContentType', 'vector');

% % Optimal lambda based on MAEM
class_zero
sample_zero
distance_zero