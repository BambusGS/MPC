function plotReportMonteCarlo(sets, sim, opts)
%PLOTREPORTMONTECARLO Monte Carlo version of plotReportClosedLoop.
% Same layout as plotReportClosedLoop (opts.layout "combined" -> <file>.png,
% "split" -> <file>_levels.png and <file>_inputs.png), but each set is
% drawn as its mean trajectory with a shaded band from the 2.5 % to the
% 97.5 % percentile over all runs.
%
% sets: struct array with fields
%   label, color
%   t          time vector [s]
%   reference  2 x nT absolute reference
%   levels     nRuns x nT x 2 absolute tank levels
%   pumps      nRuns x (nT-1) x 2 applied pump flows
%   slack      nRuns x (nT-1) x 2 (empty if not P10)
% opts: file (base path), visible

    if nargin < 3
        opts = struct();
    end
    hasSlack = any(arrayfun(@(s) ~isempty(s.slack), sets));
    baseFile = "";
    if isfield(opts, "file") && strlength(string(opts.file)) > 0
        baseFile = regexprep(string(opts.file), "\.png$", "");
    end
    inputPanels = ["pump1", "pump2"];
    if hasSlack, inputPanels = [inputPanels, "slack1", "slack2"]; end
    if isfield(opts, "layout") && opts.layout == "split"
        drawFigure(sets, sim, opts, ["level1", "level2"], appendSuffix(baseFile, "_levels"), 2.2 + 4.3 * 2);
        drawFigure(sets, sim, opts, inputPanels, appendSuffix(baseFile, "_inputs"), 2.2 + 4.3 * numel(inputPanels));
    else
        panels = ["level1", "level2", inputPanels];
        drawFigure(sets, sim, opts, panels, appendSuffix(baseFile, ""), min(23, 2.2 + 3.2 * numel(panels)));
    end
end

function drawFigure(sets, sim, opts, panels, file, figHeight)
    visible = isfield(opts, "visible") && opts.visible;
    nRows = numel(panels);
    fig = figure("Visible", onOff(visible), "Units", "centimeters", ...
        "Position", [2, 2, 16, figHeight], "Color", "w");
    layout = tiledlayout(fig, nRows, 1, "TileSpacing", "compact", "Padding", "compact");

    tMin = sets(1).t(:).' / 60;
    tInput = tMin(1:end - 1);
    limitColor = [0.45, 0.45, 0.45];
    legendHandles = gobjects(0);
    legendText = strings(0);
    limitsInLegend = false;

    for row = 1:nRows
        ax = nexttile(layout);
        hold(ax, "on"); grid(ax, "on"); box(ax, "on");
        kind = extractBefore(panels(row), strlength(panels(row)));
        i = str2double(extractAfter(panels(row), strlength(panels(row)) - 1));
        switch kind
            case "level"
                for s = 1:numel(sets)
                    h = meanBand(ax, tMin, sets(s).levels(:, :, i), sets(s).color);
                    if row == 1, legendHandles(end + 1) = h; legendText(end + 1) = sets(s).label; end %#ok<AGROW>
                end
                hRef = stairs(ax, tMin, sets(1).reference(i, :), "k--", "LineWidth", 1.0);
                if row == 1, legendHandles(end + 1) = hRef; legendText(end + 1) = "reference"; end
                ylabel(ax, sprintf("h_%d [cm]", i));
            case "pump"
                for s = 1:numel(sets)
                    h = meanBand(ax, tInput, sets(s).pumps(:, :, i), sets(s).color);
                    if row == 1 && panels(1) == "pump1", legendHandles(end + 1) = h; legendText(end + 1) = sets(s).label; end %#ok<AGROW>
                end
                hLim = yline(ax, [sim.inputMin(i), sim.inputMax(i)], "--", "Color", limitColor, "LineWidth", 0.9);
                if ~limitsInLegend, legendHandles(end + 1) = hLim(1); legendText(end + 1) = "P9/P10 input limits"; limitsInLegend = true; end
                ylabel(ax, sprintf("F_%d [cm^3/s]", i));
            case "slack"
                for s = 1:numel(sets)
                    if isempty(sets(s).slack), continue; end
                    meanBand(ax, tInput, sets(s).slack(:, :, i), sets(s).color);
                end
                ylabel(ax, sprintf("\\eta_%d [cm]", i));
                yl = ylim(ax); ylim(ax, [0, max(1, yl(2))]);
        end
        if isfield(sim, "unknownStepTime"), xline(ax, sim.unknownStepTime / 60, ":", "Color", limitColor, "HandleVisibility", "off"); end
        if isfield(sim, "knownStepTime"), xline(ax, sim.knownStepTime / 60, ":", "Color", limitColor, "HandleVisibility", "off"); end
        xlim(ax, [tMin(1), tMin(end)]);
        if row == nRows
            xlabel(ax, "Time [min]");
        else
            ax.XTickLabel = [];
        end
    end

    lgd = legend(nexttile(layout, 1), legendHandles, legendText, "Orientation", "horizontal", "NumColumns", min(5, numel(legendText)));
    lgd.Layout.Tile = "north";

    if strlength(file) > 0
        outFolder = fileparts(file);
        if strlength(outFolder) > 0 && ~exist(outFolder, "dir"), mkdir(outFolder); end
        exportgraphics(fig, file, "Resolution", 300);
    end
    if ~visible
        close(fig);
    end
end

function file = appendSuffix(baseFile, suffix)
    file = "";
    if strlength(baseFile) > 0
        file = baseFile + suffix + ".png";
    end
end

function h = meanBand(ax, t, data, color)
    % data: nRuns x nT. Mean line and 2.5-97.5 % percentile band.
    lower = percentileOverRuns(data, 2.5);
    upper = percentileOverRuns(data, 97.5);
    fill(ax, [t, fliplr(t)], [lower, fliplr(upper)], color, "FaceAlpha", 0.2, "EdgeColor", "none", "HandleVisibility", "off");
    h = plot(ax, t, mean(data, 1), "Color", color, "LineWidth", 1.2);
end

function q = percentileOverRuns(data, pct)
    % Percentile over the first dimension by linear interpolation of the
    % sorted runs (avoids a toolbox dependency).
    sorted = sort(data, 1);
    n = size(sorted, 1);
    position = 1 + (n - 1) * pct / 100;
    lowerIndex = floor(position);
    upperIndex = min(lowerIndex + 1, n);
    weight = position - lowerIndex;
    q = (1 - weight) * sorted(lowerIndex, :) + weight * sorted(upperIndex, :);
end

function s = onOff(flag)
    if flag, s = "on"; else, s = "off"; end
end
