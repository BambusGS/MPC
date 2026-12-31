function fig = p12_plot_pem(sim, preds, ttl, file)
% P12_PLOT_PEM  Validation data and open-loop (deterministic) predictions of
%   the models in preds (struct array with fields h (4 x N+1) and label).
    tm = sim.t/60;
    cols = [0 0 0; 0.85 0.33 0.10; 0.47 0.67 0.19];
    sty  = {'-', '--', ':'};
    fig = figure('Visible', 'off', 'Position', [100 100 1000 760]);
    for i = 1:4
        subplot(3, 2, i); hold on; box on; grid on;
        hD = [];
        if i <= 2
            hD = plot(tm, sim.y(i, :), '.', 'Color', [0.6 0.6 0.6], 'MarkerSize', 5);
        end
        hP = plot(tm, sim.h(i, :), '-', 'Color', [0.00 0.45 0.74], 'LineWidth', 0.8);
        h = zeros(1, numel(preds));
        for j = 1:numel(preds)
            h(j) = plot(tm, preds(j).h(i, :), sty{j}, 'Color', cols(j,:), 'LineWidth', 1.2);
        end
        ylabel(sprintf('h_%d [cm]', i));
        if i == 1
            legend([hD hP h], [{'Measurement y'}, {'Plant (stochastic)'}, {preds.label}], 'Location', 'best');
        end
    end
    for i = 1:2
        subplot(3, 2, 4+i); box on; grid on;
        stairs(tm, [sim.U(i, :) sim.U(i, end)], 'k', 'LineWidth', 1.0);
        ylabel(sprintf('F_%d [cm^3/s]', i));  xlabel('Time [min]');
    end
    p12_add_title(fig, ttl);
    if nargin >= 4 && ~isempty(file), p12_save_fig(fig, file); end
end
