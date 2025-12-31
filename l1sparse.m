clear; close all; clc;

load("sig_mix.mat");
y       = y(:);
y1_true = y1_true(:);
y2_true = y2_true(:);
y_true  = y1_true + y2_true;

N = numel(y);
t = (1:N)';

outdir = 'results_figs';
if ~exist(outdir,'dir'), mkdir(outdir); end


f1 = figure;
subplot(4,1,1); plot(t, y1_true); title('y1 true'); grid on;
subplot(4,1,2); plot(t, y2_true); title('y2 true'); grid on;
subplot(4,1,3); plot(t, y);       title('y');  grid on;
subplot(4,1,4); plot(t, y_true);  title('y true'); grid on;
exportgraphics(f1, fullfile(outdir,'signals_all.png'), 'Resolution',300);

Klist = [0,1,2,3,4,5,6,8,10,20,40,80,120];
[xK_all, J_all, bestK] = DenoiseY(y, y_true, Klist);
[~, iBestTime] = min(J_all);
y_time_best = xK_all(:, iBestTime);

[y_dct_best, Jk_D, KD_best] = denoise_dct(y, y_true, Klist);


f2 = figure;
subplot(3,1,1);
plot(t, y, 'k--'); hold on; plot(t, y_time_best, 'r'); grid on;
legend('y','hat'); title(sprintf('Spike basis (K=%d)', bestK));

subplot(3,1,2);
plot(t, y, 'k--'); hold on; plot(t, y_dct_best, 'b'); grid on;
legend('y','hat'); title(sprintf('DCT basis (K=%d)', KD_best));

subplot(3,1,3);
semilogx(Klist, J_all, '-o'); hold on; semilogx(Klist, Jk_D, '-s'); grid on;
legend('time','dct'); xlabel('K'); ylabel('err'); title('err vs K');
exportgraphics(f2, fullfile(outdir,'spike_vs_dct.png'),'Resolution',300);


T = dctmtx(N); A = [eye(N), T'];
mu_list = [1e-3 2e-3 5e-3 1e-2 2e-2 5e-2 1e-1];
max_iter = 2000; tol = 1e-6;
L = norm(A)^2; tstep = 1/L;

errs_mu = zeros(size(mu_list)); y_mu_all = zeros(N, numel(mu_list));
for i = 1:numel(mu_list)
    mu = mu_list(i); x = zeros(size(A,2),1);
    for k = 1:max_iter
        g = A'*(A*x - y);
        x_new = soft_threshold(x - tstep*g, mu*tstep);
        if norm(x_new - x) < tol, x = x_new; break; end
        x = x_new;
    end
    x1 = x(1:N); x2 = x(N+1:end);
    y_hat = x1 + T'*x2;
    y_mu_all(:,i) = y_hat;
    errs_mu(i) = 0.5 * norm(y_hat - y_true)^2;
end

[~, ib_mu] = min(errs_mu);
mu_best = mu_list(ib_mu);
y_l1_best = y_mu_all(:, ib_mu);

f3 = figure;
subplot(2,1,1);
plot(t, y, 'k--'); hold on; plot(t, y_l1_best, 'm'); grid on;
title(sprintf('l1 best μ=%.3g', mu_best), 'Interpreter', 'latex');
legend({'$y$','$\hat{y}$'}, 'Interpreter', 'latex', 'Location', 'best');
subplot(2,1,2);
semilogx(mu_list, errs_mu, '-o'); grid on;
xlabel('μ'); ylabel('err'); title('err vs μ');
exportgraphics(f3, fullfile(outdir,'l1_mu_sweep.png'),'Resolution',300);


Klist = [2,4,6,8,10,20,40,80,120];
errs_K = zeros(size(Klist)); y_omp_all = zeros(N, numel(Klist));
for i = 1:numel(Klist)
    x = omp(A, y, Klist(i));
    x1 = x(1:N); x2 = x(N+1:end);
    y_hat = x1 + T'*x2;
    y_omp_all(:,i) = y_hat;
    errs_K(i) = 0.5 * norm(y_hat - y_true)^2;
end

[~, ib_K] = min(errs_K);
K_best = Klist(ib_K);
y_omp_best = y_omp_all(:, ib_K);

f4 = figure;
subplot(2,1,1);
plot(t, y, 'k--'); hold on; plot(t, y_omp_best, 'c'); grid on;
title(sprintf('OMP best K=%d', K_best), 'Interpreter', 'latex');
legend({'$y$','$\hat{y}$'}, 'Interpreter', 'latex', 'Location', 'best');
subplot(2,1,2);
semilogx(Klist, errs_K, '-o'); grid on;
xlabel('K'); ylabel('err'); title('err vs K');
exportgraphics(f4, fullfile(outdir,'omp_k_sweep.png'),'Resolution',300);

fprintf('ℓ1:  mu_best = %.3g, err = %.3e\n', mu_best, errs_mu(ib_mu));
fprintf('OMP: K_best  = %d,    err = %.3e\n', K_best,  errs_K(ib_K));
%%
load('sig_piecewiseconstant.mat')
results = PieceDenoise(y_true, y_true, outdir);
plot(y_true)

