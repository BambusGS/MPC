function fig = p13_plot_closed_loop(rs, eco, ttl, file)
% P13_PLOT_CLOSED_LOOP  Price, cumulative pumping cost, lower-tank levels with
%   the minimum level, and pump flows for the controllers in rs.
    tm   = rs(1).t/60;
    cols = [0.85 0.33 0.10; 0.00 0.45 0.74; 0.47 0.67 0.19; 0.49 0.18 0.56];
    Ns   = size(rs(1).u, 2);
    fig  = figure('Visible', 'off', 'Position', [100 100 1000 820]);

    subplot(3, 2, 1); hold on; box on; grid on;
    stairs(tm, rs(1).c, 'k', 'LineWidth', 1.2);
    ylabel('c(t) [cost/L]');  ylim([0 1.15*max(eco.cBlocks)]);
    title('Unit pumping cost');

    subplot(3, 2, 2); hold on; box on; grid on;
    h = zeros(1, numel(rs));
    for j = 1:numel(rs)
        cc = cumsum(rs(j).c(1:Ns).*sum(rs(j).u, 1))*(rs(j).t(2) - rs(j).t(1))/1000;
        h(j) = plot(tm(2:end), cc, 'Color', cols(j,:), 'LineWidth', 1.2);
    end
    ylabel('Cumulative cost');  title('Pumping cost');
    legend(h, {rs.name}, 'Location', 'northwest');

    for i = 1:2
        subplot(3, 2, 2+i); hold on; box on; grid on;
        for j = 1:numel(rs)
            plot(tm, rs(j).h(i, :), 'Color', cols(j,:), 'LineWidth', 1.0);
        end
        plot(tm([1 end]), eco.zmin(i)*[1 1], 'k-', 'LineWidth', 1.5);
        plot(tm([1 end]), (eco.zmin(i) + eco.backoff(i))*[1 1], 'k:');
        ylabel(sprintf('h_%d [cm]', i));
        if i == 1, title('Lower-tank levels (solid: minimum, dotted: back-off)'); end
    end
    for i = 1:2
        subplot(3, 2, 4+i); hold on; box on; grid on;
        for j = 1:numel(rs)
            stairs(tm, [rs(j).u(i, :) rs(j).u(i, end)], 'Color', cols(j,:), 'LineWidth', 1.0);
        end
        plot(tm([1 end]), eco.umin(i)*[1 1], 'k:', tm([1 end]), eco.umax(i)*[1 1], 'k:');
        ylim([0 1.1*eco.umax(i)]);
        ylabel(sprintf('F_%d [cm^3/s]', i));  xlabel('Time [min]');
    end
    add_title(fig, ttl);
    if nargin >= 4 && ~isempty(file), save_fig(fig, file); end
end
