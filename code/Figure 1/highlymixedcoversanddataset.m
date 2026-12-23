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
true_basis = table2array(basis_temp(1:end, 2:5));
true_basis = true_basis ./ sum(true_basis, 1);
true_basis = true_basis';
nBins = size(true_basis,2);
nEM   = 4;

n_specimens = 200;
% ---- Generate the coversand dataset (noise‑free) --------------------
min_abundance = 0.08;
max_abundance = 0.49;

% Generate random matrix in [min_abundance, max_abundance]
abund_highmix = constrained_composition(n_specimens, nEM, min_abundance, max_abundance);
abund_highmix = abund_highmix ./ sum(abund_highmix, 2);

% sum(abund_highmix, 2)
highly_mixed_samples = abund_highmix * true_basis;   % size n_specimens x nBins
fprintf('Coversand dataset (200 samples, noise‑free):\n');
fprintf('mean abundances: %.3f %.3f %.3f %.3f\n', mean(abund_highmix));
fprintf('abundance ranges: [%.3f, %.3f]%%\n', ...
        min(abund_highmix(:)), max(abund_highmix(:)));
fprintf('sample sum check: sum = %f (should be 1)\n', mean(sum(highly_mixed_samples,2)));


X = highly_mixed_samples;
collabel =  string(colnames);
colnames = 1:length(log(colnames));

% 
% filename = 'D:\MAD-NMF\mathematics\BasEMMA-master\BasEMMA-master\coversandBasEMMA.xlsm';
% sheetname = 'coversand';
% 
% % Write strings in the first row
% writecell(cellstr(collabel(:)'), filename, ...
%     'Sheet', sheetname, 'Range', 'A1');
% 
% % Write the numeric matrix starting from the second row
% writematrix(X, filename, ...
%     'Sheet', sheetname, 'Range', 'A2');

figure('Position', [100, 100, 800, 800]);
set(gcf, 'PaperSize', [21.0 21.0]); 
set(gcf, 'PaperPosition', [0 0 21.0 21.0]);
plot(colnames, true_basis(1, :), 'b', 'LineWidth', 3)  
hold on
plot(colnames, true_basis(2, :), 'r', 'LineWidth', 3)  
plot(colnames, true_basis(3, :), 'g', 'LineWidth', 3)  
plot(colnames, true_basis(4, :), 'c', 'LineWidth', 3)  
legend('True EM 1', 'True EM 2', 'True EM 3', 'True EM 4', 'FontSize', 16)
xticks(colnames(1:4:end));
xticklabels(collabel(1:4:end))
xlabel('Grain size', 'FontSize', 26, 'FontWeight', 'bold');
ylabel('Volume content', 'FontSize', 26, 'FontWeight', 'bold');
ylim([0 0.35])
exportgraphics(gcf,'plots/coversanddatatrueems.pdf','ContentType','vector');