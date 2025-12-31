close all; clear; clc;

clear; close all; clc;
load('sig_peaks.mat');
y = y(:); 
y_true = y_true(:);

f1 = figure;
subplot(2,1,1);
plot(y, 'Color', [0.6 0.6 0.6]);
title('Noisy Signal');
xlabel('Samples'); ylabel('Amplitude');
grid on;

subplot(2,1,2);
plot(y_true, 'k', 'LineWidth', 1);
title('True Signal');
xlabel('Samples'); ylabel('Amplitude');
grid on;

set(gcf, 'Color', 'w');
exportgraphics(f1, 'Signal_subplots.png', 'Resolution', 300);


f1 = figure;
plot(y, 'k'); hold on; plot(y_true, 'r');
legend('y','y_{true}'); grid on; title('sig\_peaks: y & y_{true}');
exportgraphics(f1, 'peaks_overview.png', 'Resolution', 300);

Klist = [0,1,2,3,4,5,6,7,8,9,10,20,40,80];
[xK_all, J_all, bestK] = DenoiseY(y, y_true, Klist);

f2 = figure;
plot(Klist, J_all, 'o-','LineWidth',1.2);
xlabel('K'); ylabel('J(K)'); grid on; title('Spike basis: cost vs K');
exportgraphics(f2, 'peaks_spike_cost_vs_K.png', 'Resolution', 300);

sigma = 0.1;
tau = sigma * sqrt(2*log(N));
x_tau = y .* (abs(y) > tau);
J_tau = 0.5 * sum((x_tau - y_true).^2);

f3 = figure;
plot(y, 'g--'); hold on; plot(x_tau, 'r'); plot(y_true, 'b--');
legend('y','x_{\tau}','y_{true}'); grid on;
title(sprintf('Spike hard-thresh at \\tau (J=%.3e)', J_tau));
exportgraphics(f3, 'peaks_spike_tau.png', 'Resolution', 300);

load('sig_sparse_dct.mat');
y = y(:); y_true = y_true(:);

Klist = [0,1,2,3,4,5,6,7,8,9,10,20,40,80];
[y_dct_best, Jk_D, KD_best] = denoise_dct(y, y_true, Klist);

f4 = figure;
plot(Klist, Jk_D, 'o-','LineWidth',1.2);
xlabel('K'); ylabel('J(K)'); grid on; title('DCT basis: cost vs K');
exportgraphics(f4, 'dct_cost_vs_K.png', 'Resolution', 300);

[~, iBestTime] = min(J_all);
fprintf('Spike basis: bestK = %d,  J = %.3e\n', bestK,   J_all(iBestTime));
[~, iBestDCT]  = min(Jk_D);
fprintf('DCT   basis: bestK = %d,  J = %.3e\n', KD_best, Jk_D(iBestDCT));
