function plotReportDisturbanceNoise(result, file, visible)
%PLOTREPORTDISTURBANCENOISE Report version of plotP11DisturbanceNoise:
% disturbance flows F3, F4 acting on the plant and the measurement noise of
% y1, y2 for one closed-loop run (same layout style as plotReportClosedLoop).

    if nargin < 3
        visible = false;
    end
    tMin = result.t(:).' / 60;
    fig = figure("Visible", onOff(visible), "Units", "centimeters", ...
        "Position", [2, 2, 16, 15], "Color", "w");
    layout = tiledlayout(fig, 4, 1, "TileSpacing", "compact", "Padding", "compact");
    lineColor = [0.0000, 0.4470, 0.7410];

    for j = 1:2
        ax = nexttile(layout);
        d = result.disturbance(:, j);
        plot(ax, tMin(1:numel(d)), d, "Color", lineColor, "LineWidth", 1.0);
        ylabel(ax, sprintf("F_%d [cm^3/s]", j + 2));
        styleAxis(ax, tMin);
    end
    for j = 1:2
        ax = nexttile(layout);
        v = result.measurementNoise(:, j);
        plot(ax, tMin(1:numel(v)), v, "Color", lineColor, "LineWidth", 1.0);
        ylabel(ax, sprintf("v_%d [cm]", j));
        styleAxis(ax, tMin);
    end
    xlabel(ax, "Time [min]");
    axesList = findobj(fig, "Type", "axes");
    for a = axesList.'
        if a ~= ax, a.XTickLabel = []; end
    end

    if strlength(string(file)) > 0
        outFolder = fileparts(file);
        if strlength(outFolder) > 0 && ~exist(outFolder, "dir"), mkdir(outFolder); end
        exportgraphics(fig, file, "Resolution", 300);
    end
    if ~visible
        close(fig);
    end
end

function styleAxis(ax, tMin)
    grid(ax, "on"); box(ax, "on");
    xlim(ax, [tMin(1), tMin(end)]);
end

function s = onOff(flag)
    if flag, s = "on"; else, s = "off"; end
end
