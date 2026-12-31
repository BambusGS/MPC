function fig = p12_plot_ekf(sim, ests, prm, ttl, file)
% P12_PLOT_EKF  True states vs CD-EKF estimates (levels h1..h4, disturbances
%   F3, F4). A +-2 sd band is drawn for the first estimate.
    tm  = sim.t/60;
    cols = [0.00 0.45 0.74; 0.85 0.33 0.10];
    scl  = [1./(prm.rho*prm.A); 1; 1];
    Xt   = [sim.h; sim.F];
    names = {'h_1 [cm]','h_2 [cm]','h_3 [cm]','h_4 [cm]','F_3 [cm^3/s]','F_4 [cm^3/s]'};
    fig = figure('Visible', 'off', 'Position', [100 100 1000 760]);
    for i = 1:6
        subplot(3, 2, i); hold on; box on; grid on;
        xs = scl(i)*ests(1).x(i, :);  sd = scl(i)*ests(1).sd(i, :);
        hB = fill([tm fliplr(tm)], [xs+2*sd fliplr(xs-2*sd)], cols(1,:), ...
                  'FaceAlpha', 0.15, 'EdgeColor', 'none');
        hT = plot(tm, Xt(i, :), 'k', 'LineWidth', 1.2);
        h  = zeros(1, numel(ests));
        for j = 1:numel(ests)
            h(j) = plot(tm, scl(i)*ests(j).x(i, :), 'Color', cols(j,:), 'LineWidth', 1.0);
        end
        if i == 5 && isfield(sim, 'Fmean')
            plot(tm(1:end-1), sim.Fmean(1, :), 'k:', 'LineWidth', 1.0);
        end
        ylabel(names{i});
        if i > 4, xlabel('Time [min]'); end
        if i == 1
            legend([hT h hB], [{'True'}, {ests.label}, {'\pm2\sigma'}], 'Location', 'best');
        end
    end
    p12_add_title(fig, ttl);
    if nargin >= 5 && ~isempty(file), p12_save_fig(fig, file); end
end
