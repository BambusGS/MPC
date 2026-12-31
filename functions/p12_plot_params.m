function fig = p12_plot_params(prm, est, p0, file)
% P12_PLOT_PARAMS  Estimated parameters with 95 % confidence intervals,
%   relative to the true values.
    n  = numel(prm.theta);
    r  = est.p./prm.theta;  ci = 1.96*est.se./prm.theta;
    fig = figure('Visible', 'off', 'Position', [100 100 800 380]);
    hold on; box on; grid on;
    plot([0.5 n+0.5], [1 1], 'k-');
    h1 = errorbar(1:n, r, ci, 'o');
    set(h1, 'Color', [0.00 0.45 0.74], 'LineWidth', 1.2, 'MarkerFaceColor', [0.00 0.45 0.74]);
    h2 = plot(1:n, p0./prm.theta, 'x', 'Color', [0.85 0.33 0.10], 'MarkerSize', 9, 'LineWidth', 1.5);
    set(gca, 'XTick', 1:n, 'XTickLabel', prm.thetaNames);
    xlim([0.5 n+0.5]);  ylabel('Parameter / true value [-]');
    legend([h1 h2], {'ML-PEM estimate \pm 95 % CI', 'Initial guess'}, 'Location', 'best');
    title('Identified parameters relative to the true parameters');
    if nargin >= 4 && ~isempty(file), p12_save_fig(fig, file); end
end
