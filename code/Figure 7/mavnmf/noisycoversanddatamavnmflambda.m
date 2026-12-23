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
lambda = [0:0.0001:0.001];
r = 4; 
angles_class_mean_mavnmf = NaN(length(lambda), sample_num);
angles_sample_mean_mavnmf = NaN(length(lambda), sample_num);
dis_mavnmf = NaN(length(lambda), sample_num);
class_mavnmf = NaN(length(lambda), 2);
sample_mavnmf = NaN(length(lambda), 2);
distance_mavnmf = NaN(length(lambda), 2);

options.timemax = Inf;
options.maxiter = 1000;
options.display = 0; 
options.model = 5;

for i = 1:length(lambda)
        options.lambda = lambda(i);
    for j = 1:sample_num
        X = P_noisy_all(:,:,j);
        abundance_matrix = A_all(:,:,j);
        [A_mavnmf,S_mavnmf,e_max,er1_max,er2_max] = minvolNMF(X,r,options);
        A_mavnmf = A_mavnmf';
        S_mavnmf = S_mavnmf';
        S_mavnmf = S_mavnmf./sum(S_mavnmf, 1);
        [S_mavnmf, A_mavnmf] = matchCol(S_mavnmf, endmember_matrix', A_mavnmf);
        S_mavnmf = S_mavnmf';
        A_mavnmf = A_mavnmf';
    
        angles_class_mavnmf = NaN(r, 1);
        angles_sample_mavnmf = NaN(n_specimens, 1);
        
        for k = 1:r
            angles_class_mavnmf(k) = spectral_angle(endmember_matrix(k,:)', S_mavnmf(k,:)');
        end
        
        for k = 1:n_specimens
            angles_sample_mavnmf(k) = spectral_angle(abundance_matrix(k, :)', A_mavnmf(k, :)');
        end
    
        angles_class_mean_mavnmf(i, j) = mean(angles_class_mavnmf * 180/pi);
        
        angles_sample_mean_mavnmf(i, j) = mean(angles_sample_mavnmf * 180/pi);
        
        dis_mavnmf(i, j) = norm(CK * S_mavnmf, 'fro')^2;  
    end
 
    class_mavnmf(i, :) = [mean(angles_class_mean_mavnmf(i, :)), std(angles_class_mean_mavnmf(i, :))];

    sample_mavnmf(i, :) = [mean(angles_sample_mean_mavnmf(i, :)), std(angles_sample_mean_mavnmf(i, :))];

    distance_mavnmf(i, :) = [mean(dis_mavnmf(i, :)), std(dis_mavnmf(i, :))];

end
save('noisycoversanddatamavnmflambda.mat', 'lambda', 'angles_class_mean_mavnmf', 'angles_sample_mean_mavnmf', 'dis_mavnmf')

% Optimal lambda based on MAEM
[min_MAEM, idx1] = min(class_mavnmf(:,1));
lambda_MAEM = lambda(idx1)
class_mavnmf(idx1,:)
[min(class_mavnmf(:, 2)), max(class_mavnmf(:, 2))]

% Optimal lambda based on MAAB
[min_MAAB, idx2] = min(sample_mavnmf(:,1));
lambda_MAAB = lambda(idx2)
sample_mavnmf(idx2,:)
sample_mavnmf(idx1,:)
[min(sample_mavnmf(:, 2)), max(sample_mavnmf(:, 2))]

figure;
hold on;

errorbar(lambda, sample_mavnmf(:,1), ...
    sample_mavnmf(:,2), ...
    'r-', 'LineWidth', 1.5, 'CapSize', 3);
errorbar(lambda, class_mavnmf(:,1), ...
    class_mavnmf(:,2), ...
    'b-', 'LineWidth', 1.5, 'CapSize', 3);

xlabel('$\lambda$', 'Interpreter', 'latex');
ylabel('Angular error (degrees)');

legend('$\overline{\mathrm{MAAB}}, SD_{\mathrm{MAAB}}$', ...
       '$\overline{\mathrm{MAEM}}, SD_{\mathrm{MAEM}}$', ...
       'Interpreter', 'latex', ...
       'Location', 'best');

xlim([0 lambda(end)]);
set(gca, 'FontSize', 12);

box on;
hold off;

% Set the background color to white
set(gcf, 'Color', 'w');
% Save as a vector PDF for publication
exportgraphics(gcf, 'noisycoversanddatamavnmflambda.pdf', ...
    'ContentType', 'vector');

clear all; close all; clc;
cd('D:\MAD-NMF\mathematics\AnalySize-master-modify\AnalySize-master');
restoredefaultpath
addpath(genpath('D:\MAD-NMF\mathematics\AnalySize-master-modify\AnalySize-master'))

load('noisycoversanddatamavnmflambda.mat')

for i = 1:length(lambda)
 
    class_mavnmf(i, :) = [mean(angles_class_mean_mavnmf(i, :)), std(angles_class_mean_mavnmf(i, :))];

    sample_mavnmf(i, :) = [mean(angles_sample_mean_mavnmf(i, :)), std(angles_sample_mean_mavnmf(i, :))];

    distance_mavnmf(i, :) = [mean(dis_mavnmf(i, :)), std(dis_mavnmf(i, :))];

end

% Optimal lambda based on MAEM
[min_MAEM, idx1] = min(class_mavnmf(:,1));
lambda_MAEM = lambda(idx1)
class_mavnmf(idx1,:)
[min(class_mavnmf(:, 2)), max(class_mavnmf(:, 2))]

% Optimal lambda based on MAAB
[min_MAAB, idx2] = min(sample_mavnmf(:,1));
lambda_MAAB = lambda(idx2)
sample_mavnmf(idx2,:)
sample_mavnmf(idx1,:)
[min(sample_mavnmf(:, 2)), max(sample_mavnmf(:, 2))]

figure;
hold on;

errorbar(lambda, sample_mavnmf(:,1), ...
    sample_mavnmf(:,2), ...
    'r-', 'LineWidth', 1.5, 'CapSize', 3);
errorbar(lambda, class_mavnmf(:,1), ...
    class_mavnmf(:,2), ...
    'b-', 'LineWidth', 1.5, 'CapSize', 3);

xlabel('$\lambda$', 'Interpreter', 'latex');
ylabel('Angular error (degrees)');

legend('$\overline{\mathrm{MAAB}}, SD_{\mathrm{MAAB}}$', ...
       '$\overline{\mathrm{MAEM}}, SD_{\mathrm{MAEM}}$', ...
       'Interpreter', 'latex', ...
       'Location', 'best');

xlim([0 lambda(end)]);
set(gca, 'FontSize', 12);

box on;
hold off;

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
lambda = 0.0001; 
r = 4; 
angles_class_mean_mavnmf = NaN(length(lambda), sample_num);
angles_sample_mean_mavnmf = NaN(length(lambda), sample_num);
dis_mavnmf = NaN(length(lambda), sample_num);
class_mavnmf = NaN(length(lambda), 2);
sample_mavnmf = NaN(length(lambda), 2);
distance_mavnmf = NaN(length(lambda), 2);
options.timemax = Inf;
options.maxiter = 1000;
options.display = 0; 
options.model = 5;

A_all_estimated = NaN(n_specimens, 4, sample_num);
endmember_matrix_estimated = NaN(4, n, sample_num);
for i = 1:length(lambda)
        options.lambda = lambda(i);
    for j = 1:sample_num
        X = P_noisy_all(:,:,j+sample_num);
        abundance_matrix = A_all(:,:,j+sample_num);
        [A_mavnmf,S_mavnmf,e_max,er1_max,er2_max] = minvolNMF(X,r,options);
        A_mavnmf = A_mavnmf';
        S_mavnmf = S_mavnmf';
        S_mavnmf = S_mavnmf./sum(S_mavnmf, 1);
        [S_mavnmf, A_mavnmf] = matchCol(S_mavnmf, endmember_matrix', A_mavnmf);
        S_mavnmf = S_mavnmf';
        A_mavnmf = A_mavnmf';

        A_all_estimated(:, :, j) = A_mavnmf;
        endmember_matrix_estimated(:, :, j) = S_mavnmf;
        angles_class_mavnmf = NaN(r, 1);
        angles_sample_mavnmf = NaN(n_specimens, 1);
        
        for k = 1:r
            angles_class_mavnmf(k) = spectral_angle(endmember_matrix(k,:)', S_mavnmf(k,:)');
        end
        
        for k = 1:n_specimens
            angles_sample_mavnmf(k) = spectral_angle(abundance_matrix(k, :)', A_mavnmf(k, :)');
        end
    
        angles_class_mean_mavnmf(i, j) = mean(angles_class_mavnmf * 180/pi);
        
        angles_sample_mean_mavnmf(i, j) = mean(angles_sample_mavnmf * 180/pi);
        
        dis_mavnmf(i, j) = norm(CK * S_mavnmf, 'fro')^2; 

    end
 
    class_mavnmf(i, :) = [mean(angles_class_mean_mavnmf(i, :)), std(angles_class_mean_mavnmf(i, :))];

    sample_mavnmf(i, :) = [mean(angles_sample_mean_mavnmf(i, :)), std(angles_sample_mean_mavnmf(i, :))];

    distance_mavnmf(i, :) = [mean(dis_mavnmf(i, :)), std(dis_mavnmf(i, :))];

end
save('noisycoversanddatamavnmfmeanstandard.mat', 'lambda', 'angles_class_mean_mavnmf', 'angles_sample_mean_mavnmf', 'dis_mavnmf')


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

exportgraphics(gcf, 'noisycoversanddatamavnmfems.pdf', ...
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

exportgraphics(gcf, 'noisycoversanddatamavnmfabundances.pdf', ...
    'ContentType', 'vector');

class_mavnmf
sample_mavnmf
distance_mavnmf
