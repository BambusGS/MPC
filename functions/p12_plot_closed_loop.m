function fig = p12_plot_closed_loop(rs, prm, ocp, ttl, file)
% P12_PLOT_CLOSED_LOOP  Closed-loop comparison of controllers in rs (struct
%   array from p12_closed_loop): levels and set points, pump flows with
%   bounds, true and estimated disturbances.
    tm = rs(1).t/60;
    cols = [0.85 0.33 0.10; 0.00 0.45 0.74];
    fig = figure('Visible', 'off', 'Position', [100 100 1000 800]);
    for i = 1:2
        subplot(3, 2, i); hold on; box on; grid on;
        h = zeros(1, numel(rs));
        for j = 1:numel(rs)
            h(j) = plot(tm, rs(j).h(i, :), 'Color', cols(j,:), 'LineWidth', 1.2);
        end
        hr = stairs(tm, rs(1).zref(i, :), 'k--', 'LineWidth', 1.0);
        ylabel(sprintf('h_%d [cm]', i));
        if i == 1, legend([h hr], [{rs.name}, {'Set point'}], 'Location', 'best'); end
    end
    for i = 1:2
        subplot(3, 2, 2+i); hold on; box on; grid on;
        for j = 1:numel(rs)
            stairs(tm, [rs(j).u(i, :) rs(j).u(i, end)], 'Color', cols(j,:), 'LineWidth', 1.0);
        end
        plot(tm([1 end]), ocp.umin(i)*[1 1], 'k:', tm([1 end]), ocp.umax(i)*[1 1], 'k:');
        ylim([0 1.1*ocp.umax(i)]);
        ylabel(sprintf('F_%d [cm^3/s]', i));
    end
    for i = 1:2
        subplot(3, 2, 4+i); hold on; box on; grid on;
        ht = plot(tm, rs(1).F(i, :), 'Color', [0.6 0.6 0.6], 'LineWidth', 0.8);
        h = zeros(1, numel(rs));
        for j = 1:numel(rs)
            h(j) = plot(tm, rs(j).xf(4+i, :), 'Color', cols(j,:), 'LineWidth', 1.2);
        end
        ylabel(sprintf('F_%d [cm^3/s]', i+2));  xlabel('Time [min]');
        if i == 1
            legend([ht h], [{'True'}, strcat({rs.name}, ' estimate')], 'Location', 'best');
        end
    end
    p12_add_title(fig, ttl);
    if nargin >= 5 && ~isempty(file), p12_save_fig(fig, file); end
end
