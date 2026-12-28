function plotMPCrun(result, sim, displayFigures)
    matlabBlue = [0.0000, 0.4470, 0.7410];
    matlabOrange = [0.8500, 0.3250, 0.0980];
    matlabYellow = [0.9290, 0.6940, 0.1250];
    matlabPurple = [0.4940, 0.1840, 0.5560];
    pump1RequestColor = 0.75 * matlabBlue;
    pump2RequestColor = 0.75 * matlabOrange;
    limitColor = [0.50, 0.08, 0.18];

    if nargin < 3
        displayFigures = false;
    end
    visibility = "off";
    if displayFigures
        visibility = "on";
    end
    if ~exist(sim.figureDirectory, "dir")
        mkdir(sim.figureDirectory);
    end

    timeMinutes = result.t(:) / 60;
    inputTimeMinutes = timeMinutes(1:size(result.pumpFlow, 2));
    output = result.output;
    reference = result.reference;
    isDeviation = isfield(result, "outputMode") && result.outputMode == "deviation";
    if ~strcmp(result.backend, "nominal")
        titleText = problem11FigureTitle(result, sprintf("%s (seed %d)", result.backend, result.seed));
    else
        titleText = sprintf("%s: %s model, %s MPC, %s backend", problemLabel(result), result.model, result.controller, result.backend);
    end

    fig = figure("Name", titleText, "Visible", visibility, "Position", [100, 100, 840, 690]);
    figCleanup = onCleanup(@() closeIfHidden(fig));
    tiledlayout(2, 1, "TileSpacing", "compact", "Padding", "compact");

    ax = nexttile;
    hold(ax, "on");
    plot(ax, timeMinutes, output(1, :).', "-", "Color", matlabBlue, "LineWidth", 1.4, "DisplayName", "y1");
    plot(ax, timeMinutes, reference(1, :).', "--", "Color", matlabOrange, "LineWidth", 1.2, "DisplayName", "r1");
    plot(ax, timeMinutes, output(2, :).', "-", "Color", matlabYellow, "LineWidth", 1.4, "DisplayName", "y2");
    plot(ax, timeMinutes, reference(2, :).', ":", "Color", matlabPurple, "LineWidth", 1.2, "DisplayName", "r2");
    if isDeviation
        ylabel(ax, "\Delta y [cm]");
    else
        ylabel(ax, "Height [cm]");
    end
    title(ax, "Tank Heights and References");
    legend(ax, "Location", "best");
    grid(ax, "on");

    [flowMin, flowMax] = pumpFlowLimits(result, sim);
    nominalFlows = [sim.F1; sim.F2];
    ax = nexttile;
    hold(ax, "on");
    stairs(ax, inputTimeMinutes, result.pumpFlow(1, :).', "-", "Color", matlabBlue, "LineWidth", 1.4, "DisplayName", "F1 real");
    if ~strcmp(result.backend, "nominal")
        requestedFlow1 = nominalFlows(1) + result.inputDeviation(1, :).';
        stairs(ax, inputTimeMinutes, requestedFlow1, ":", "Color", pump1RequestColor, "LineWidth", 1.2, "DisplayName", "F1 u");
    end
    stairs(ax, inputTimeMinutes, result.pumpFlow(2, :).', "-", "Color", matlabOrange, "LineWidth", 1.4, "DisplayName", "F2 real");
    if ~strcmp(result.backend, "nominal")
        requestedFlow2 = nominalFlows(2) + result.inputDeviation(2, :).';
        stairs(ax, inputTimeMinutes, requestedFlow2, ":", "Color", pump2RequestColor, "LineWidth", 1.2, "DisplayName", "F2 u");
    end
    yline(ax, flowMin(1), "--", "Color", limitColor, "LineWidth", 1.2, "DisplayName", "min");
    yline(ax, flowMax(1), "--", "Color", limitColor, "LineWidth", 1.2, "DisplayName", "max");
    ylabel(ax, "Pump flow [cm^3/s]");
    xlabel("Time [min]");
    title(ax, "Pump Flows");
    legend(ax, "Location", "best");
    grid(ax, "on");
    sgtitle(titleText, "Interpreter", "none");

    savePath = fullfile(sim.figureDirectory, sprintf("%s_%s_%s_%s.png", problemFilePrefix(result), result.model, result.controller, result.backend));
    exportgraphics(fig, savePath, 'Resolution', 400);
    delete(figCleanup);
end

function prefix = problemFilePrefix(result)
    if strcmp(result.backend, "nominal")
        prefix = sprintf("problem%s", result.controller(2:end));
    else
        prefix = 'problem11';
    end
end

function [flowMin, flowMax] = pumpFlowLimits(result, sim)
    if any(strcmp(result.controller, {"P9", "P10"}))
        flowMin = sim.inputMin(:);
        flowMax = sim.inputMax(:);
    else
        flowMin = sim.physicalInputMin(:);
        flowMax = sim.physicalInputMax(:);
    end
    if numel(flowMin) ~= 2 || numel(flowMax) ~= 2 || any(flowMin > flowMax)
        error("plotMPCrun:invalidFlowLimits", "Each pump must have one valid minimum and maximum flow.");
    end
end

function label = problemLabel(result)
    if strcmp(result.backend, "nominal")
        label = result.controller;
    else
        label = 'P11';
    end
end

function closeIfHidden(fig)
    if isgraphics(fig) && strcmpi(fig.Visible, "off")
        close(fig);
    end
end
