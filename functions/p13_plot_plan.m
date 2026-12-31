function fig = p13_plot_plan(tp, plans, ck, eco, ttl, file)
% P13_PLOT_PLAN  Open-loop economic OCP solutions at one sample: price over
%   the horizon, predicted levels of the controller model, response of the
%   true nonlinear model to the same inputs, and the optimal pump flows.
%   plans: struct array with fields name, z (2 x N+1), zNL (2 x N+1), U (2 x N).
    tm = tp/60;
    cols = [0.85 0.33 0.10; 0.00 0.45 0.74];
    fig = figure('Visible', 'off', 'Position', [100 100 1000 760]);
    subplot(3, 2, [1 2]); hold on; box on; grid on;
    stairs(tm, [ck ck(end)], 'k', 'LineWidth', 1.2);
    ylabel('c [cost/L]');  ylim([0 1.6*max(eco.cBlocks)]);
    title('Price forecast over the horizon');
    hL = [];  labL = {};
    for j = 1:numel(plans)
        hL(end+1) = plot(NaN, NaN, '-', 'Color', cols(j,:), 'LineWidth', 1.4); %#ok<AGROW>
        hL(end+1) = plot(NaN, NaN, ':', 'Color', cols(j,:), 'LineWidth', 1.6); %#ok<AGROW>
        labL = [labL, {[plans(j).name ' prediction'], [plans(j).name ' plan on nonlinear model']}]; %#ok<AGROW>
    end
    legend(hL, labL, 'Location', 'northwest');
    for i = 1:2
        subplot(3, 2, 2+i); hold on; box on; grid on;
        for j = 1:numel(plans)
            plot(tm, plans(j).z(i, :), '-', 'Color', cols(j,:), 'LineWidth', 1.4);
            plot(tm, plans(j).zNL(i, :), ':', 'Color', cols(j,:), 'LineWidth', 1.6);
        end
        plot(tm([1 end]), eco.zmin(i)*[1 1], 'k-', 'LineWidth', 1.5);
        plot(tm([1 end]), (eco.zmin(i) + eco.backoff(i))*[1 1], 'k:');
        ylabel(sprintf('h_%d [cm]', i));
    end
    for i = 1:2
        subplot(3, 2, 4+i); hold on; box on; grid on;
        for j = 1:numel(plans)
            stairs(tm, [plans(j).U(i, :) plans(j).U(i, end)], 'Color', cols(j,:), 'LineWidth', 1.2);
        end
        ylim([0 1.1*eco.umax(i)]);
        ylabel(sprintf('F_%d [cm^3/s]', i));  xlabel('Prediction time [min]');
    end
    p12_add_title(fig, ttl);
    if nargin >= 6 && ~isempty(file), p12_save_fig(fig, file); end
end
