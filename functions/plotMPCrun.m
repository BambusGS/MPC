function plotMPCrun(result, sim, displayFigures)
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
    titleText = sprintf("%s: %s model, %s MPC, %s backend", problemLabel(result), result.model, result.controller, result.backend);

    fig = figure("Name", titleText, "Visible", visibility, "Position", [100, 100, 840, 690]);
    figCleanup = onCleanup(@() closeIfHidden(fig));
    tiledlayout(4, 1, "TileSpacing", "compact", "Padding", "compact");

    for j = 1:2
        ax = nexttile;
        plot(ax, timeMinutes, output(j, :).', "LineWidth", 1.4, "DisplayName", "Output");
        hold(ax, "on");
        plot(ax, timeMinutes, reference(j, :).', "--", "LineWidth", 1.2, "Color", [0.4660, 0.6740, 0.1880], "DisplayName", "Reference");
        if isDeviation
            ylabel(ax, sprintf("\\Delta y%d [cm]", j));
        else
            ylabel(ax, sprintf("y%d [cm]", j));
        end
        title(ax, sprintf("Tank %d", j));
        legend(ax, "Location", "best");
        grid(ax, "on");
    end

    [flowMin, flowMax] = pumpFlowLimits(result, sim);
    nominalFlows = [sim.F1; sim.F2];
    wineRed = [0.50, 0.08, 0.18];
    for j = 1:2
        ax = nexttile;
        appliedFlow = result.pumpFlow(j, :).';
        requestedFlow = nominalFlows(j) + result.inputDeviation(j, :).';
        stairs(ax, inputTimeMinutes, appliedFlow, "LineWidth", 1.4, "DisplayName", "Applied flow");
        hold(ax, "on");
        if strcmp(result.backend, "non-lin")
            stairs(ax, inputTimeMinutes, requestedFlow, ":", "Color", [0, 0.3352, 0.5557], "LineWidth", 1.2, "DisplayName", "Controller request");
        end
        yline(ax, nominalFlows(j), "--", "Color", [0.45, 0.45, 0.45], "DisplayName", "Nominal");
        ylabel(ax, sprintf("F%d [cm^3/s]", j));
        yline(ax, flowMin(j), "--", "Color", wineRed, "LineWidth", 1.2, "DisplayName", "min");
        yline(ax, flowMax(j), "--", "Color", wineRed, "LineWidth", 1.2, "DisplayName", "max");
        title(ax, sprintf("Pump F%d", j));
        legend(ax, "Location", "best");
        grid(ax, "on");
    end
    xlabel("Time [min]");
    sgtitle(titleText, "Interpreter", "none");

    savePath = fullfile(sim.figureDirectory, sprintf("%s_%s_%s_%s.png", problemFilePrefix(result), result.model, result.controller, result.backend));
    exportgraphics(fig, savePath, 'Resolution', 400);
    delete(figCleanup);
end

function prefix = problemFilePrefix(result)
    if strcmp(result.backend, "linear")
        prefix = sprintf("problem%s", result.controller(2:end));
    else
        prefix = 'problem11';
    end
end

function [flowMin, flowMax] = pumpFlowLimits(result, sim)
    if strcmp(result.controller, "P9")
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
    if strcmp(result.backend, "linear")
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
