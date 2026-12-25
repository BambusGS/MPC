function plotReportClosedLoop(cases, sim, opts)
%PLOTREPORTCLOSEDLOOP Common closed-loop figure template for Chapters 8-11.
%
% Every run is shown in one full-width figure <file>.png with one column of
% panels (opts.layout = "combined", default), or split into two figures
% (opts.layout = "split"):
%   <file>_levels.png   h1 and h2 with reference (and soft band +-gamma for P10)
%   <file>_inputs.png   applied F1 and F2 with the P9/P10 input limits,
%                       slack eta1 and eta2 (only if a P10 case is shown),
%                       estimated integrating disturbances N1 and N2 (opts.showBias)
% Every case (controller, model, backend, ...) is one color/line style, so
% several runs can be overlaid in the same panels.
%
% cases: struct array with fields
%   result     output of runClosedLoopSimulation
%   label      legend text
%   color      RGB triplet
%   lineStyle  (optional) default "-"
% opts: struct with optional fields
%   file       base path without extension; "_levels.png" and "_inputs.png" are appended
%   showSlack  default: true if any case uses P10
%   showBand   default: same as showSlack
%   showBias   default: false
%   timeWindow [t1, t2] in minutes, default: whole simulation
%   visible    default: false

    if nargin < 3
        opts = struct();
    end
    isP10 = arrayfun(@(c) strcmp(c.result.controller, "P10"), cases);
    showSlack = getOpt(opts, "showSlack", any(isP10));
    showBand = getOpt(opts, "showBand", showSlack);
    showBias = getOpt(opts, "showBias", false);
    baseFile = "";
    if isfield(opts, "file") && strlength(string(opts.file)) > 0
        baseFile = regexprep(string(opts.file), "\.png$", "");
    end

    levelPanels = ["level1", "level2"];
    inputPanels = ["pump1", "pump2"];
    if showSlack, inputPanels = [inputPanels, "slack1", "slack2"]; end
    if showBias, inputPanels = [inputPanels, "bias1", "bias2"]; end

    if getOpt(opts, "layout", "combined") == "split"
        drawFigure(cases, sim, opts, levelPanels, isP10, showBand, appendSuffix(baseFile, "_levels"), 2.2 + 4.3 * 2);
        drawFigure(cases, sim, opts, inputPanels, isP10, showBand, appendSuffix(baseFile, "_inputs"), 2.2 + 4.3 * numel(inputPanels));
    else
        % All panels in one figure of at most about one page height.
        panels = [levelPanels, inputPanels];
        drawFigure(cases, sim, opts, panels, isP10, showBand, appendSuffix(baseFile, ""), min(23, 2.2 + 3.2 * numel(panels)));
    end
end

function drawFigure(cases, sim, opts, panels, isP10, showBand, file, figHeight)
    visible = getOpt(opts, "visible", false);
    nRows = numel(panels);
    fig = figure("Visible", onOff(visible), "Units", "centimeters", ...
        "Position", [2, 2, 16, figHeight], "Color", "w");
    layout = tiledlayout(fig, nRows, 1, "TileSpacing", "compact", "Padding", "compact");

    ref = cases(1).result;
    tMin = ref.t(:).' / 60;
    tInput = [tMin(1:end - 1), tMin(end)];
    limitColor = [0.45, 0.45, 0.45];
    bandColor = [0.85, 0.85, 0.85];
    gammaBand = 0;
    if showBand && isfield(sim, "gamma"), gammaBand = sim.gamma; end
    timeWindow = getOpt(opts, "timeWindow", [tMin(1), tMin(end)]);

    legendHandles = gobjects(0);
    legendText = strings(0);
    firstPanel = true;
    limitsInLegend = false;

    for row = 1:nRows
        ax = nexttile(layout);
        hold(ax, "on"); grid(ax, "on"); box(ax, "on");
        kind = extractBefore(panels(row), strlength(panels(row)));
        i = str2double(extractAfter(panels(row), strlength(panels(row)) - 1));
        switch kind
            case "level"
                r = ref.reference(i, :);
                if gammaBand > 0
                    hBand = fillStepBand(ax, tMin, r - gammaBand, r + gammaBand, bandColor);
                    if firstPanel, legendHandles(end + 1) = hBand; legendText(end + 1) = sprintf("band \\pm%g cm", gammaBand); end
                end
                for c = 1:numel(cases)
                    y = absoluteLevels(cases(c).result);
                    h = plot(ax, tMin, y(i, :), "Color", cases(c).color, "LineStyle", lineStyleOf(cases(c)), "LineWidth", 1.2);
                    if firstPanel, legendHandles(end + 1) = h; legendText(end + 1) = cases(c).label; end
                end
                hRef = stairs(ax, tMin, r, "Color", "k", "LineStyle", "--", "LineWidth", 1.0);
                if firstPanel, legendHandles(end + 1) = hRef; legendText(end + 1) = "reference"; end
                ylabel(ax, sprintf("h_%d [cm]", i));
                setLimits(ax, [], [r, levelsOfAll(cases, i)]);
            case "pump"
                for c = 1:numel(cases)
                    F = cases(c).result.pumpFlow(i, :);
                    h = stairs(ax, tInput, [F, F(end)], "Color", cases(c).color, "LineStyle", lineStyleOf(cases(c)), "LineWidth", 1.0);
                    if firstPanel, legendHandles(end + 1) = h; legendText(end + 1) = cases(c).label; end
                end
                hLim = yline(ax, [sim.inputMin(i), sim.inputMax(i)], "--", "Color", limitColor, "LineWidth", 0.9);
                if ~limitsInLegend, legendHandles(end + 1) = hLim(1); legendText(end + 1) = "P9/P10 input limits"; limitsInLegend = true; end
                ylabel(ax, sprintf("F_%d [cm^3/s]", i));
                allF = cell2mat(arrayfun(@(c) c.result.pumpFlow(i, :), cases, "UniformOutput", false));
                setLimits(ax, [0, 600], allF);
            case "slack"
                for c = 1:numel(cases)
                    if ~isP10(c), continue; end
                    s = cases(c).result.slack(i, :);
                    stairs(ax, tInput, [s, s(end)], "Color", cases(c).color, "LineStyle", lineStyleOf(cases(c)), "LineWidth", 1.0);
                end
                ylabel(ax, sprintf("\\eta_%d [cm]", i));
                ylim(ax, [0, max(1, 1.1 * maxSlack(cases(isP10), i))]);
            case "bias"
                for c = 1:numel(cases)
                    res = cases(c).result;
                    if isempty(res.biasStates), continue; end
                    n = res.stateEstimate(res.biasStates(i), :);
                    plot(ax, tMin(1:numel(n)), n, "Color", cases(c).color, "LineStyle", lineStyleOf(cases(c)), "LineWidth", 1.0);
                end
                ylabel(ax, sprintf("N_%d estimate [cm^3/s]", i));
        end
        for tStep = stepTimesMinutes(sim)
            xline(ax, tStep, ":", "Color", limitColor, "LineWidth", 0.8, "HandleVisibility", "off");
        end
        xlim(ax, timeWindow);
        if row == nRows
            xlabel(ax, "Time [min]");
        else
            ax.XTickLabel = [];
        end
        firstPanel = false;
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

function y = absoluteLevels(result)
    y = result.output;
    if isfield(result, "outputMode") && result.outputMode == "deviation"
        y = y + result.outputOffset;
    end
end

function values = levelsOfAll(cases, i)
    values = cell2mat(arrayfun(@(c) absoluteLevels(c.result), cases, "UniformOutput", false));
    values = values(i, :);
end

function m = maxSlack(cases, i)
    m = 0;
    for c = 1:numel(cases)
        m = max(m, max(cases(c).result.slack(i, :)));
    end
end

function h = fillStepBand(ax, t, lower, upper, color)
    % Shaded band that follows a piecewise-constant reference.
    [tStep, lowerStep] = stairs(t, lower);
    [~, upperStep] = stairs(t, upper);
    h = fill(ax, [tStep; flipud(tStep)], [lowerStep; flipud(upperStep)], color, "EdgeColor", "none");
end

function setLimits(ax, defaultLimits, data)
    % Default range (if given), widened if the data leaves it.
    data = data(isfinite(data));
    lower = min([defaultLimits(:).', data]);
    upper = max([defaultLimits(:).', data]);
    margin = 0.05 * (upper - lower);
    ylim(ax, [lower - margin, upper + margin]);
end

function times = stepTimesMinutes(sim)
    times = [];
    if isfield(sim, "unknownStepTime"), times(end + 1) = sim.unknownStepTime / 60; end
    if isfield(sim, "knownStepTime"), times(end + 1) = sim.knownStepTime / 60; end
end

function style = lineStyleOf(c)
    style = "-";
    if isfield(c, "lineStyle") && ~isempty(c.lineStyle)
        style = c.lineStyle;
    end
end

function value = getOpt(opts, name, default)
    if isfield(opts, name) && ~isempty(opts.(name))
        value = opts.(name);
    else
        value = default;
    end
end

function s = onOff(flag)
    if flag, s = "on"; else, s = "off"; end
end
