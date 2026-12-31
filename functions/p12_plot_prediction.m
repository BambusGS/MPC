function fig = p12_plot_prediction(tp, preds, zbar, ttl, file)
% P12_PLOT_PREDICTION  Open-loop OCP solution at one sample: predicted levels
%   of the controller model and the response of the nonlinear model to the
%   same input sequence, together with the optimal inputs.
%   preds: struct array with fields name, z (2 x N+1, controller prediction),
%   zNL (2 x N+1, nonlinear response), U (2 x N).
    tm = tp/60;
    cols = [0.85 0.33 0.10; 0.00 0.45 0.74];
    fig = figure('Visible', 'off', 'Position', [100 100 1000 560]);
    for i = 1:2
        subplot(2, 2, i); hold on; box on; grid on;
        h = [];  lab = {};
        for j = 1:numel(preds)
            h(end+1) = plot(tm, preds(j).z(i, :), '-', 'Color', cols(j,:), 'LineWidth', 1.4); %#ok<AGROW>
            h(end+1) = plot(tm, preds(j).zNL(i, :), ':', 'Color', cols(j,:), 'LineWidth', 1.6); %#ok<AGROW>
            lab = [lab, {[preds(j).name ' prediction'], [preds(j).name ' plan on nonlinear model']}]; %#ok<AGROW>
        end
        h(end+1) = stairs(tm, [zbar(i, 1) zbar(i, :)], 'k--');
        lab{end+1} = 'Set point';
        ylabel(sprintf('z_%d [cm]', i));
        if i == 1, legend(h, lab, 'Location', 'best'); end
    end
    for i = 1:2
        subplot(2, 2, 2+i); hold on; box on; grid on;
        for j = 1:numel(preds)
            stairs(tm, [preds(j).U(i, :) preds(j).U(i, end)], 'Color', cols(j,:), 'LineWidth', 1.2);
        end
        ylabel(sprintf('F_%d [cm^3/s]', i));  xlabel('Prediction time [min]');
    end
    p12_add_title(fig, ttl);
    if nargin >= 5 && ~isempty(file), p12_save_fig(fig, file); end
end
