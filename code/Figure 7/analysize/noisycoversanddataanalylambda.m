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
lambda = 0:0.1:10; 
r = 4; 
alpha = 5;
angles_class_mean_analy = NaN(length(lambda), sample_num);
angles_sample_mean_analy = NaN(length(lambda), sample_num);
dis_analy = NaN(length(lambda), sample_num);
class_analy = NaN(length(lambda), 2);
sample_analy = NaN(length(lambda), 2);
distance_analy = NaN(length(lambda), 2);
MaxIter = 1000;
Reps = 1;

for i = 1:length(lambda)
        Regs = [alpha, lambda(i)];
    for j = 1:sample_num
        X = P_noisy_all(:,:,j);
        abundance_matrix = A_all(:,:,j);
        [S_analy, A_analy] = HALS_NMF(X, r, MaxIter, Reps, Regs);
        S_analy = S_analy';
        A_analy = A_analy';
        [S_analy, A_analy] = matchCol(S_analy, endmember_matrix', A_analy);
        S_analy = S_analy';
        A_analy = A_analy';
    
        angles_class_analy = NaN(r, 1);
        angles_sample_analy = NaN(n_specimens, 1);
        
        for k = 1:r
            angles_class_analy(k) = spectral_angle(endmember_matrix(k,:)', S_analy(k,:)');
        end
        
        for k = 1:n_specimens
            angles_sample_analy(k) = spectral_angle(abundance_matrix(k, :)', A_analy(k, :)');
        end
    
        angles_class_mean_analy(i, j) = mean(angles_class_analy * 180/pi);
        
        angles_sample_mean_analy(i, j) = mean(angles_sample_analy * 180/pi);
        
        dis_analy(i, j) = norm(CK * S_analy, 'fro')^2;  
    end
 
    class_analy(i, :) = [mean(angles_class_mean_analy(i, :)), std(angles_class_mean_analy(i, :))];

    sample_analy(i, :) = [mean(angles_sample_mean_analy(i, :)), std(angles_sample_mean_analy(i, :))];

    distance_analy(i, :) = [mean(dis_analy(i, :)), std(dis_analy(i, :))];

end
save('noisycoversanddataanalylambda.mat', 'alpha', 'lambda', 'angles_class_mean_analy', 'angles_sample_mean_analy', 'dis_analy')

% Optimal lambda based on MAEM
[min_MAEM, idx1] = min(class_analy(:,1));
lambda_MAEM = lambda(idx1)
class_analy(idx1,:)
[min(class_analy(:, 2)), max(class_analy(:, 2))]

% Optimal lambda based on MAAB
[min_MAAB, idx2] = min(sample_analy(:,1));
lambda_MAAB = lambda(idx2)
sample_analy(idx2,:)
sample_analy(idx1,:)
[min(sample_analy(:, 2)), max(sample_analy(:, 2))]

figure;
hold on;

errorbar(lambda, sample_analy(:,1), ...
    sample_analy(:,2), ...
    'r-', 'LineWidth', 1.5, 'CapSize', 3);
errorbar(lambda, class_analy(:,1), ...
    class_analy(:,2), ...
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
exportgraphics(gcf, 'noisycoversanddataanalylambda.pdf', ...
    'ContentType', 'vector');

clear all; close all; clc;
cd('D:\MAD-NMF\mathematics\AnalySize-master-modify\AnalySize-master');
restoredefaultpath
addpath(genpath('D:\MAD-NMF\mathematics\AnalySize-master-modify\AnalySize-master'))

load('noisycoversanddataanalylambda.mat')

for i = 1:length(lambda)
 
    class_analy(i, :) = [mean(angles_class_mean_analy(i, :)), std(angles_class_mean_analy(i, :))];

    sample_analy(i, :) = [mean(angles_sample_mean_analy(i, :)), std(angles_sample_mean_analy(i, :))];

    distance_analy(i, :) = [mean(dis_analy(i, :)), std(dis_analy(i, :))];

end

% Optimal lambda based on MAEM
[min_MAEM, idx1] = min(class_analy(2:end,1));
lambda_MAEM = lambda(idx1+1)
class_analy(idx1+1,:)
[min(class_analy(2:end, 2)), max(class_analy(2:end, 2))]

% Optimal lambda based on MAAB
[min_MAAB, idx2] = min(sample_analy(2:end,1));
lambda_MAAB = lambda(idx2+1)
sample_analy(idx2+1,:)
sample_analy(idx1+1,:)
[min(sample_analy(2:end, 2)), max(sample_analy(2:end, 2))]

figure;
hold on;

errorbar(lambda(2:end), sample_analy(2:end,1), ...
    sample_analy(2:end,2), ...
    'r-', 'LineWidth', 1.5, 'CapSize', 3);
errorbar(lambda(2:end), class_analy(2:end,1), ...
    class_analy(2:end,2), ...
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
lambda = 0.1; 
alpha = 5;
r = 4; 
angles_class_mean_analy = NaN(length(lambda), sample_num);
angles_sample_mean_analy = NaN(length(lambda), sample_num);
dis_analy = NaN(length(lambda), sample_num);
class_analy = NaN(length(lambda), 2);
sample_analy = NaN(length(lambda), 2);
distance_analy = NaN(length(lambda), 2);
MaxIter = 1000;
Reps = 1;

A_all_estimated = NaN(n_specimens, 4, sample_num);
endmember_matrix_estimated = NaN(4, n, sample_num);
for i = 1:length(lambda)
        Regs = [alpha, lambda(i)];
    for j = 1:sample_num
        X = P_noisy_all(:,:,j+sample_num);
        abundance_matrix = A_all(:,:,j+sample_num);
        [S_analy, A_analy] = HALS_NMF(X, r, MaxIter, Reps, Regs);
        S_analy = S_analy';
        A_analy = A_analy';
        [S_analy, A_analy] = matchCol(S_analy, endmember_matrix', A_analy);
        S_analy = S_analy';
        A_analy = A_analy';

        A_all_estimated(:, :, j) = A_analy;
        endmember_matrix_estimated(:, :, j) = S_analy;
        angles_class_analy = NaN(r, 1);
        angles_sample_analy = NaN(n_specimens, 1);
        
        for k = 1:r
            angles_class_analy(k) = spectral_angle(endmember_matrix(k,:)', S_analy(k,:)');
        end
        
        for k = 1:n_specimens
            angles_sample_analy(k) = spectral_angle(abundance_matrix(k, :)', A_analy(k, :)');
        end
    
        angles_class_mean_analy(i, j) = mean(angles_class_analy * 180/pi);
        
        angles_sample_mean_analy(i, j) = mean(angles_sample_analy * 180/pi);
        
        dis_analy(i, j) = norm(CK * S_analy, 'fro')^2; 

    end
 
    class_analy(i, :) = [mean(angles_class_mean_analy(i, :)), std(angles_class_mean_analy(i, :))];

    sample_analy(i, :) = [mean(angles_sample_mean_analy(i, :)), std(angles_sample_mean_analy(i, :))];

    distance_analy(i, :) = [mean(dis_analy(i, :)), std(dis_analy(i, :))];

end
save('noisycoversanddataanalymeanstandard.mat', 'alpha', 'lambda', 'angles_class_mean_analy', 'angles_sample_mean_analy', 'dis_analy')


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

exportgraphics(gcf, 'noisycoversanddataanalyems.pdf', ...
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

exportgraphics(gcf, 'noisycoversanddataanalyabundances.pdf', ...
    'ContentType', 'vector');

class_analy
sample_analy
distance_analy
