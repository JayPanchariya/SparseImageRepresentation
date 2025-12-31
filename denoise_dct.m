function [y_denoised, Jk_D, KD_best] = denoise_dct(y, y_true, Klist)
    Y_dct = dct(y);
    Ytrue_dct = dct(y_true);
    Klist = unique(Klist(:).');
    Jk_D = zeros(1, numel(Klist));

    fig3 = figure('Visible', 'off');
    plot(abs(Y_dct), 'r', 'LineWidth', 1.2); hold on;
    plot(abs(Ytrue_dct), 'b', 'LineWidth', 1.2);
    legend('|DCT(y)| noisy', '|DCT(y_{true})| true');
    title('DCT of noisy and true signals');
    xlabel('Coefficient index'); ylabel('Magnitude');
    exportgraphics(fig3, 'DCT_of_signal.png', 'Resolution', 300);
    close(fig3);

    N = numel(y);
    [~, idx] = sort(abs(Y_dct), 'descend');
    y_denoised_all = zeros(N, numel(Klist));

    for p = 1:numel(Klist)
        k = Klist(p);
        Yhat = zeros(size(Y_dct));
        if k > 0
            keep = idx(1:k);
            Yhat(keep) = Y_dct(keep);
        end
        y_dct_inv = idct(Yhat);
        y_denoised_all(:, p) = y_dct_inv;
        Jk_D(p) = 0.5 * sum((y_dct_inv - y_true).^2);

        fig4 = figure('Visible', 'off');
        plot(y, 'g--', 'LineWidth', 1.0); hold on;
        plot(y_dct_inv, 'r', 'LineWidth', 1.2);
        plot(y_true, 'b--', 'LineWidth', 1.2);
        legend('Noisy y', 'Denoised signal', 'True y_{true}');
        title(['Reconstructed signals for K = ', num2str(k)]);
        xlabel('Sample index'); ylabel('Amplitude');
        filename = ['DCT_Denoised_K_' num2str(k) '.png'];
        exportgraphics(fig4, filename, 'Resolution', 300);
        close(fig4);
    end

    f5 = figure('Visible', 'off');
    plot(Klist, Jk_D, 'o-', 'LineWidth', 1.2);
    xlabel('K'); ylabel('Cost J(K)');
    title('Reconstruction error vs K');
    grid on;
    exportgraphics(f5, 'DCT_JK_curve.png', 'Resolution', 300);
    close(f5);

    [~, idx_best] = min(Jk_D);
    KD_best = Klist(idx_best);
    y_denoised = y_denoised_all(:, idx_best);
    fprintf('Best K = %d\n', KD_best);
end
