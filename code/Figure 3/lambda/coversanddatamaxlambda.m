clear all; close all; clc;
cd('D:\MAD-NMF\mathematics\AnalySize-master-modify\AnalySize-master');
restoredefaultpath
addpath(genpath('D:\MAD-NMF\mathematics\AnalySize-master-modify\AnalySize-master'))
rng(42); % Set seed for reproducibility
%% Parameters
load('coversanddata_noisefree_100.mat');
n_specimens = 200;          % Number of specimens
[K, n] = size(endmember_matrix);
CK = eye(K) - ones(K)/K;
% Grain size vector


%%
sample_num = 50;
lambda = 0:0.1:10; 
r = 4; 
alpha = 500;
angles_class_mean_max = NaN(length(lambda), sample_num);
angles_sample_mean_max = NaN(length(lambda), sample_num);
dis_max = NaN(length(lambda), sample_num);
class_max = NaN(length(lambda), 2);
sample_max = NaN(length(lambda), 2);
distance_max = NaN(length(lambda), 2);
MaxIter = 1000;

for i = 1:length(lambda)
        Regs = [alpha, lambda(i)];
    for j = 1:sample_num
        X = P_all(:,:,j);
        abundance_matrix = A_all(:,:,j);
        [S_max, A_max] = MAD_NMF_SimplexProj(X, r, MaxIter, Regs);
        S_max = S_max';
        A_max = A_max';
        [S_max, A_max] = matchCol(S_max, endmember_matrix', A_max);
        S_max = S_max';
        A_max = A_max';
    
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
save('coversanddatamaxlambda.mat', 'alpha', 'lambda', 'angles_class_mean_max', 'angles_sample_mean_max', 'dis_max')

% Optimal lambda based on MAEM
[min_MAEM, idx1] = min(class_max(:,1));
lambda_MAEM = lambda(idx1)
class_max(idx1,:)
[min(class_max(:, 2)), max(class_max(:, 2))]

% Optimal lambda based on MAAB
[min_MAAB, idx2] = min(sample_max(:,1));
lambda_MAAB = lambda(idx2)
sample_max(idx2,:)
sample_max(idx1,:)
[min(sample_max(:, 2)), max(sample_max(:, 2))]

figure;
hold on;

errorbar(lambda, sample_max(:,1), ...
    sample_max(:,2), ...
    'r-', 'LineWidth', 1.5, 'CapSize', 3);
errorbar(lambda, class_max(:,1), ...
    class_max(:,2), ...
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
exportgraphics(gcf, 'coversanddatamaxlambda.pdf', ...
    'ContentType', 'vector');

clear all; close all; clc;
cd('D:\MAD-NMF\mathematics\AnalySize-master-modify\AnalySize-master');
restoredefaultpath
addpath(genpath('D:\MAD-NMF\mathematics\AnalySize-master-modify\AnalySize-master'))

load('coversanddatamaxlambda.mat')

for i = 1:length(lambda)
 
    class_max(i, :) = [mean(angles_class_mean_max(i, :)), std(angles_class_mean_max(i, :))];

    sample_max(i, :) = [mean(angles_sample_mean_max(i, :)), std(angles_sample_mean_max(i, :))];

    distance_max(i, :) = [mean(dis_max(i, :)), std(dis_max(i, :))];

end

% Optimal lambda based on MAEM
[min_MAEM, idx1] = min(class_max(:,1));
lambda_MAEM = lambda(idx1)
class_max(idx1,:)
[min(class_max(:, 2)), max(class_max(:, 2))]

% Optimal lambda based on MAAB
[min_MAAB, idx2] = min(sample_max(:,1));
lambda_MAAB = lambda(idx2)
sample_max(idx2,:)
sample_max(idx1,:)
[min(sample_max(:, 2)), max(sample_max(:, 2))]

figure;
hold on;

errorbar(lambda, sample_max(:,1), ...
    sample_max(:,2), ...
    'r-', 'LineWidth', 1.5, 'CapSize', 3);
errorbar(lambda, class_max(:,1), ...
    class_max(:,2), ...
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