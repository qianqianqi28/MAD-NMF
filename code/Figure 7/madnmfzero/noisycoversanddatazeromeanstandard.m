clear all; close all; clc;
cd('D:\MAD-NMF\mathematics\AnalySize-master-modify\AnalySize-master');
restoredefaultpath
addpath(genpath('D:\MAD-NMF\mathematics\AnalySize-master-modify\AnalySize-master'))
rng(42); % Set seed for reproducibility
%% Parameters
load('coversanddata_noisy_100.mat');
n_specimens = 200;          % Number of specimens
[K, n] = size(endmember_matrix);
CK = eye(K) - ones(K)/K;
% Grain size vector


%%
sample_num = 50;
lambda = 0; 
alpha = 320;
r = 4; 
angles_class_mean_zero = NaN(length(lambda), sample_num);
angles_sample_mean_zero = NaN(length(lambda), sample_num);
dis_zero = NaN(length(lambda), sample_num);
class_zero = NaN(length(lambda), 2);
sample_zero = NaN(length(lambda), 2);
distance_zero = NaN(length(lambda), 2);
MaxIter = 1000;


A_all_estimated = NaN(n_specimens, 4, sample_num);
endmember_matrix_estimated = NaN(4, n, sample_num);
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
save('noisycoversanddatazeromeanstandard.mat', 'angles_class_mean_zero', 'angles_sample_mean_zero', 'dis_zero')


%% Figures: Mean estimated end-members

S_mean = mean(endmember_matrix_estimated, 3);

figure('Position', [100, 100, 800, 800]);
set(gcf, 'PaperSize', [21.0 21.0]);
set(gcf, 'PaperPosition', [0 0 21.0 21.0]);

h1 = plot(colnames, endmember_matrix, 'k-+', 'LineWidth', 3);
hold on

h2 = plot(colnames, S_mean(1,:), 'b', 'LineWidth', 3);
h3 = plot(colnames, S_mean(2,:), 'r', 'LineWidth', 3);
h4 = plot(colnames, S_mean(3,:), 'g', 'LineWidth', 3);
h5 = plot(colnames, S_mean(4,:), 'c', 'LineWidth', 3);

legend([h1(1), h2, h3, h4, h5], ...
    {'True EMs', 'Esti. EM 1', 'Esti. EM 2', ...
     'Esti. EM 3', 'Esti. EM 4'}, ...
    'Location', 'best', 'FontSize', 16);

xticks(colnames(1:4:end));
xticklabels(collabel(1:4:end));

xlabel('Grain size', 'FontSize', 26, 'FontWeight', 'bold');
ylabel('Volume content', 'FontSize', 26, 'FontWeight', 'bold');

% ylim([0 0.35]);
box on;
hold off;

exportgraphics(gcf, 'noisycoversanddatazeroems.pdf', ...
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

colors = {'b', 'r', 'g', 'c'};
h = gobjects(1,4);

for k = 1:4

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
    {'1:1', 'Specimens: EM1', 'Specimens: EM2', ...
     'Specimens: EM3', 'Specimens: EM4'}, ...
    'Location', 'northwest', 'FontSize', 16);

axis equal;
xlim([0 1]);
ylim([0 1]);

box on;
hold off;

exportgraphics(gcf, 'noisycoversanddatazeroabundances.pdf', ...
    'ContentType', 'vector');


class_zero
sample_zero
distance_zero