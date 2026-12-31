function fig = p13_plot_disturbance(rs, ttl, file)
% P13_PLOT_DISTURBANCE  True disturbances F3, F4 (and the mean of F3) with the
%   estimates of the CD-EKF / CD-KF of each controller.
    tm = rs(1).t/60;
    cols = [0.85 0.33 0.10; 0.00 0.45 0.74; 0.47 0.67 0.19];
    fig = figure('Visible', 'off', 'Position', [100 100 1000 380]);
    for i = 1:2
        subplot(1, 2, i); hold on; box on; grid on;
        ht = plot(tm, rs(1).F(i, :), 'Color', [0.6 0.6 0.6], 'LineWidth', 0.8);
        hm = plot(tm(1:end-1), rs(1).Fmean(i, :), 'k--');
        h = zeros(1, numel(rs));
        for j = 1:numel(rs)
            h(j) = plot(tm, rs(j).xf(4+i, :), 'Color', cols(j,:), 'LineWidth', 1.1);
        end
        ylabel(sprintf('F_%d [cm^3/s]', i+2));  xlabel('Time [min]');
        if i == 1
            legend([ht hm h], [{'True', 'True mean'}, strcat({rs.name}, ' estimate')], 'Location', 'best');
        end
    end
    p12_add_title(fig, ttl);
    if nargin >= 3 && ~isempty(file), p12_save_fig(fig, file); end
end
