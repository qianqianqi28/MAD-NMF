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
lambda = 2.3; 
alpha = 320;
r = 4; 
angles_class_mean_max = NaN(length(lambda), sample_num);
angles_sample_mean_max = NaN(length(lambda), sample_num);
dis_max = NaN(length(lambda), sample_num);
class_max = NaN(length(lambda), 2);
sample_max = NaN(length(lambda), 2);
distance_max = NaN(length(lambda), 2);
MaxIter = 1000;


A_all_estimated = NaN(n_specimens, 4, sample_num);
endmember_matrix_estimated = NaN(4, n, sample_num);
for i = 1:length(lambda)
        Regs = [alpha, lambda(i)];
    for j = 1:sample_num
        X = P_noisy_all(:,:,j+sample_num);
        abundance_matrix = A_all(:,:,j+sample_num);
        [S_max, A_max] = MAD_NMF_SimplexProj(X, r, MaxIter, Regs);
        S_max = S_max';
        A_max = A_max';
        [S_max, A_max] = matchCol(S_max, endmember_matrix', A_max);
        S_max = S_max';
        A_max = A_max';

        A_all_estimated(:, :, j) = A_max;
        endmember_matrix_estimated(:, :, j) = S_max;
        angles_class_max = NaN(r, 1);
        angles_sample_max = NaN(n_specimens, 1);
        
        for k = 1:r
            angles_class_max(k) = spectral_angle(endmember_matrix(k,:)', S_max(k,:)');
        end
        
        for k = 1:n_specimens
            angles_sample_max(k) = spectral_angle(abundance_matrix(k, :)', A_max(k, :)');
        end
    
        angles_class_mean_max(i, j) = mean(angles_class_max * 180/pi);
        
        angles_sample_mean_max(i, j) = mean(angles_sample_max * 180/pi);
        
        dis_max(i, j) = norm(CK * S_max, 'fro')^2; 

    end
 
    class_max(i, :) = [mean(angles_class_mean_max(i, :)), std(angles_class_mean_max(i, :))];

    sample_max(i, :) = [mean(angles_sample_mean_max(i, :)), std(angles_sample_mean_max(i, :))];

    distance_max(i, :) = [mean(dis_max(i, :)), std(dis_max(i, :))];

end
save('noisycoversanddatamaxmeanstandard.mat', 'angles_class_mean_max', 'angles_sample_mean_max', 'dis_max')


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

exportgraphics(gcf, 'noisycoversanddatamaxems.pdf', ...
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

exportgraphics(gcf, 'noisycoversanddatamaxabundances.pdf', ...
    'ContentType', 'vector');


class_max
sample_max
distance_max