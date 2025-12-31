function results = PieceDenoise(y, y_true, outdir)

addpath(genpath('/Users/jayotsana/Documents/sem_3_labs/DESIRE/useful_files'))

h = MakeONFilter('Haar');
W = FWT_PO(y, 0, h);
N = numel(W);

Klist = [0 1 2 3 4 5 8 10 15 20 30 40 60 80 120];
mseK = zeros(size(Klist));
xhatK = cell(size(Klist));

[~, idx_sorted] = sort(abs(W), 'descend');

for q = 1:numel(Klist)
    K = Klist(q);
    mask = false(size(W));
    if K > 0
        mask(idx_sorted(1:min(K, N))) = true;
    end
    WK = zeros(size(W));
    WK(mask) = W(mask);
    xhat = IWT_PO(WK, 0, h);
    mseK(q) = mean((xhat - y_true).^2);
    xhatK{q} = xhat;
end

[~, bestIdx] = min(mseK);
bestK = Klist(bestIdx);
x_best = xhatK{bestIdx};

fig3 = figure;
plot(y, 'Color', [0.6 0.6 0.6]); hold on;
xlabel('Samples'); ylabel('Amplitude'); title('Piecewise Signal y');
grid on; set(gcf, 'Color', 'w');
exportgraphics(fig3, 'Tsignalpiecewise.png', 'Resolution', 300);

fig1 = figure;
plot(y, 'Color', [0.6 0.6 0.6]); hold on;
plot(y_true, 'k', 'LineWidth', 1);
plot(x_best, 'r', 'LineWidth', 1.2);
xlabel('Samples'); ylabel('Amplitude'); title('Haar Denoising');
grid on; set(gcf, 'Color', 'w');
exportgraphics(fig1, 'THaar_denoising.png', 'Resolution', 300);

fig2 = figure;
stem(Klist, mseK, 'filled');
xlabel('K'); ylabel('MSE'); title('MSE vs K');
grid on; set(gcf, 'Color', 'w');
exportgraphics(fig2, 'TMSE_vs_K.png', 'Resolution', 300);
%%

y = y(:); y_true = y_true(:);
N1 = numel(y);
outdir = 'out'; if ~exist(outdir,'dir'), mkdir(outdir); end

T = dctmtx(N1);
A = [eye(N1), T'];
mu_list = [1e-3 2e-3 5e-3 1e-2 2e-2 5e-2 1e-1];
max_iter = 2000; tol = 1e-6;
L = norm(A)^2; tstep = 1/L;
errs_mu = zeros(size(mu_list)); y_mu_all = zeros(N1, numel(mu_list));

for i = 1:numel(mu_list)
    mu = mu_list(i); x = zeros(size(A,2),1);
    for k = 1:max_iter
        g = A'*(A*x - y);
        x_new = soft_threshold(x - tstep*g, mu*tstep);
        if norm(x_new - x) < tol, x = x_new; break; end
        x = x_new;
    end
    x1 = x(1:N1); x2 = x(N1+1:end);
    y_hat = x1 + T'*x2;
    y_mu_all(:,i) = y_hat;
    errs_mu(i) = 0.5 * norm(y_hat - y_true)^2;
end

[~, ib_mu] = min(errs_mu);
mu_best = mu_list(ib_mu);
y_l1_best = y_mu_all(:, ib_mu);

f3 = figure;
subplot(2,1,1);
plot(y, 'k--'); hold on; plot(y_l1_best, 'm'); grid on;
title(sprintf('l1 best μ=%.3g', mu_best), 'Interpreter', 'latex');
legend({'$y$','$\hat{y}$'}, 'Interpreter', 'latex', 'Location', 'best');
subplot(2,1,2);
semilogx(mu_list, errs_mu, '-o'); grid on;
xlabel('\mu'); ylabel('MSE'); title('MSE vs \mu');
set(gcf,'Color','w');
exportgraphics(f3, fullfile(outdir,'TPiecel1_mu_sweep.png'),'Resolution',300);

Klist = [2 4 6 8 10 20 40 80 120];
errs_K = zeros(size(Klist)); y_omp_all = zeros(N1, numel(Klist));

for i = 1:numel(Klist)
    x = omp(A, y, Klist(i));
    x1 = x(1:N1); x2 = x(N1+1:end);
    y_hat = x1 + T'*x2;
    y_omp_all(:,i) = y_hat;
    errs_K(i) = 0.5 * norm(y_hat - y_true)^2;
end

[~, ib_K] = min(errs_K);
K_best = Klist(ib_K);
y_omp_best = y_omp_all(:, ib_K);

f4 = figure;
subplot(2,1,1);
plot(y, 'k--'); hold on; plot(y_omp_best, 'c'); grid on;
title(sprintf('OMP best K = %d', K_best), 'Interpreter', 'latex');
legend({'$y$','$\hat{y}$'}, 'Interpreter', 'latex', 'Location', 'best');
subplot(2,1,2);
semilogx(Klist, errs_K, '-o'); grid on;
xlabel('K'); ylabel('MSE'); title('MSE vs K');
set(gcf,'Color','w');
exportgraphics(f4, fullfile(outdir,'TPieceomp_k_sweep.png'),'Resolution',300);

fprintf('ℓ1:  mu_best = %.3g, MSE = %.3e\n', mu_best, errs_mu(ib_mu));
fprintf('OMP: K_best  = %d,    MSE = %.3e\n', K_best,  errs_K(ib_K));
end



