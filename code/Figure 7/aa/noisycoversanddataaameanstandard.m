clear all; close all; clc;
cd('D:\MAD-NMF\mathematics\AnalySize-master-modify\AnalySize-master');
restoredefaultpath
addpath(genpath('D:\MAD-NMF\mathematics\AnalySize-master-modify\AnalySize-master'))
rng(42); % Set seed for reproducibility
%% Parameters
load('coversanddata_noisy_100.mat');
load('noisycoversanddataaaestimatedfrompython.mat');
n_specimens = 200;          % Number of specimens
[K, n] = size(endmember_matrix);
CK = eye(K) - ones(K)/K;
% Grain size vector

%%
sample_num = 50;
lambda = 0; 
r = 4; 
angles_class_mean_aa = NaN(length(lambda), sample_num);
angles_sample_mean_aa = NaN(length(lambda), sample_num);
dis_aa = NaN(length(lambda), sample_num);
class_aa = NaN(length(lambda), 2);
sample_aa = NaN(length(lambda), 2);
distance_aa = NaN(length(lambda), 2);
for i = 1:length(lambda)
    for j = 1:sample_num
        j
        abundance_matrix = A_all(:,:,j+sample_num);
        A_aa = A_all_estimated(:, :, j);
        S_aa = endmember_matrix_estimated(:, :, j);
        S_aa = S_aa';
        A_aa = A_aa';
        [S_aa, A_aa] = matchCol(S_aa, endmember_matrix', A_aa);
        S_aa = S_aa';
        A_aa = A_aa';
        A_all_estimated(:, :, j) = A_aa;
        endmember_matrix_estimated(:, :, j) = S_aa;
        angles_class_aa = NaN(r, 1);
        angles_sample_aa = NaN(n_specimens, 1);        
        for k = 1:r
            angles_class_aa(k) = spectral_angle(endmember_matrix(k,:)', S_aa(k,:)');
        end
        
        for k = 1:n_specimens
            angles_sample_aa(k) = spectral_angle(abundance_matrix(k, :)', A_aa(k, :)');
        end
    
        angles_class_mean_aa(i, j) = mean(angles_class_aa * 180/pi);
        
        angles_sample_mean_aa(i, j) = mean(angles_sample_aa * 180/pi);
        
        dis_aa(i, j) = norm(CK * S_aa, 'fro')^2; 

    end
 
    class_aa(i, :) = [mean(angles_class_mean_aa(i, :)), std(angles_class_mean_aa(i, :))];

    sample_aa(i, :) = [mean(angles_sample_mean_aa(i, :)), std(angles_sample_mean_aa(i, :))];

    distance_aa(i, :) = [mean(dis_aa(i, :)), std(dis_aa(i, :))];

end
save('noisycoversanddataaameanstandard.mat', 'angles_class_mean_aa', 'angles_sample_mean_aa', 'dis_aa')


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

exportgraphics(gcf, 'noisycoversanddataaaems.pdf', ...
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

exportgraphics(gcf, 'noisycoversanddataaaabundances.pdf', ...
    'ContentType', 'vector');

class_aa
sample_aa
distance_aa