function [xK_all, J_all, bestK] = DenoiseY(y, y_true, Klist)
    y = y(:);
    y_true = y_true(:);
    if numel(y) ~= numel(y_true)
        error('y and y_true must have the same length.');
    end
    N = numel(y);
    Klist = unique(Klist(:).');
    Klist = max(0, min(Klist, N));
    [~, idx] = sort(abs(y), 'descend');
    xK_all = zeros(N, numel(Klist));
    J_all = zeros(1, numel(Klist));
    for p = 1:numel(Klist)
        k = Klist(p);
        xK = zeros(N, 1);
        if k > 0
            keep = idx(1:k);
            xK(keep) = y(keep);
        end
        xK_all(:, p) = xK;
        J_all(p) = 0.5 * sum((xK - y_true).^2);
        fig = figure();
        plot(y, 'g--', 'DisplayName', 'Noisy y'); hold on;
        plot(xK, 'r', 'LineWidth', 1, 'DisplayName', sprintf('Denoised x_K, K=%d', k));
        plot(y_true, 'b--', 'LineWidth', 1, 'DisplayName', 'True signal x_{true}');
        legend('Location','best');
        xlabel('Sample index'); ylabel('Amplitude');
        title(sprintf('Hard Thresholding Denoising for K = %d', k));
        grid on;
        filename = sprintf('Denoised_K_%d.png', k);
        exportgraphics(fig, filename, 'Resolution', 300);
        close(fig);
    end
    [~, iBest] = min(J_all);
    bestK = Klist(iBest);
end
