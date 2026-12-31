function fig = p12_plot_innov(t, ests, ttl, file)
% P12_PLOT_INNOV  Innovations e_k = y_k - y_k|k-1 with +-2 sqrt(Re) of the first filter.
    tm = t/60;
    cols = [0.00 0.45 0.74; 0.85 0.33 0.10];
    fig = figure('Visible', 'off', 'Position', [100 100 1000 420]);
    for i = 1:2
        subplot(1, 2, i); hold on; box on; grid on;
        h = zeros(1, numel(ests));
        for j = 1:numel(ests)
            h(j) = plot(tm, ests(j).e(i, :), 'Color', cols(j,:), 'LineWidth', 0.8);
        end
        s = 2*sqrt(squeeze(ests(1).Re(i, i, :)))';
        hb = plot(tm, s, 'k--', tm, -s, 'k--');
        ylabel(sprintf('e_%d [cm]', i));  xlabel('Time [min]');
        if i == 1, legend([h hb(1)], [{ests.label}, {'\pm2 Re^{1/2}'}], 'Location', 'best'); end
    end
    p12_add_title(fig, ttl);
    if nargin >= 4 && ~isempty(file), p12_save_fig(fig, file); end
end
