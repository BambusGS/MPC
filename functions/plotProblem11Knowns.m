function plotProblem11Knowns(knownResult, unknownResult, sim, displayFigures)
    if nargin < 4
        displayFigures = false;
    end
    if ~isequal(knownResult.t, unknownResult.t) || ...
            ~isequal(knownResult.reference, unknownResult.reference)
        error("plotProblem11Knowns:incompatibleResults", ...
            "The known and unknown runs must use the same time and reference trajectories.");
    end
    if ~exist(sim.figureDirectory, "dir")
        mkdir(sim.figureDirectory);
    end

    matlabBlue = [0.0000, 0.4470, 0.7410];
    matlabOrange = [0.8500, 0.3250, 0.0980];
    referenceColor = [0.45, 0.45, 0.45];
    limitColor = [0.50, 0.08, 0.18];
    stepColor = [0.35, 0.35, 0.35];
    visibility = "off";
    if displayFigures
        visibility = "on";
    end

    timeMinutes = knownResult.t(:) / 60;
    inputTimeMinutes = timeMinutes(1:size(knownResult.pumpFlow, 2));
    fig = figure("Name", "Known vs unknown reference steps", "Visible", visibility, "Position", [100, 100, 840, 690]);
    figCleanup = onCleanup(@() closeIfHidden(fig));
    tiledlayout(2, 2, "TileSpacing", "compact", "Padding", "compact");

    for outputIndex = 1:2
        ax = nexttile;
        hold(ax, "on");
        plot(ax, timeMinutes, knownResult.reference(outputIndex, :).', ":", "Color", referenceColor, "LineWidth", 1.3, "DisplayName", "Reference");
        plot(ax, timeMinutes, knownResult.output(outputIndex, :).', "-", "Color", matlabBlue, "LineWidth", 1.4, "DisplayName", "Steps known");
        plot(ax, timeMinutes, unknownResult.output(outputIndex, :).', ":", "Color", matlabOrange, "LineWidth", 1.4, "DisplayName", "Steps unknown");
        ylabel(ax, "Height [cm]");
        xlabel(ax, "Time [min]");
        title(ax, sprintf("Tank y%d", outputIndex));
        legend(ax, "Location", "best");
        grid(ax, "on");
    end

    [flowMin, flowMax] = pumpFlowLimits(knownResult, sim);
    for inputIndex = 1:2
        ax = nexttile;
        hold(ax, "on");
        stairs(ax, inputTimeMinutes, knownResult.pumpFlow(inputIndex, :).', "-", "Color", matlabBlue, "LineWidth", 1.4, "DisplayName", "Steps known");
        stairs(ax, inputTimeMinutes, unknownResult.pumpFlow(inputIndex, :).', ":", "Color", matlabOrange, "LineWidth", 1.4, "DisplayName", "Steps unknown");
        yline(ax, flowMin(inputIndex), "--", "Color", limitColor, "LineWidth", 1.2, "DisplayName", "Min");
        yline(ax, flowMax(inputIndex), "--", "Color", limitColor, "LineWidth", 1.2, "DisplayName", "Max");
        xline(ax, sim.unknownStepTime / 60, ":", "Color", stepColor, "LineWidth", 1.1, "DisplayName", "Step times");
        xline(ax, sim.knownStepTime / 60, ":", "Color", stepColor, "LineWidth", 1.1, "HandleVisibility", "off");
        ylabel(ax, "Pump flow [cm^3/s]");
        xlabel(ax, "Time [min]");
        title(ax, sprintf("Pump F%d", inputIndex));
        % Manual legend placement
        if inputIndex == 1
            legend(ax, "Location", "southeast");
        else
            legend(ax, "Location", "northeast");
        end
        grid(ax, "on");
    end

    titleText = sprintf("%s model, %s MPC: both reference steps known vs unknown", knownResult.model, knownResult.controller);
    sgtitle(titleText, "Interpreter", "none");
    savePath = fullfile(sim.figureDirectory, sprintf("problem11_%s_%s_%s_known_vs_unknown.png", knownResult.model, knownResult.controller, knownResult.backend));
    exportgraphics(fig, savePath, "Resolution", 400);
    delete(figCleanup);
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
        error("plotProblem11Knowns:invalidFlowLimits", "Each pump must have one valid minimum and maximum flow.");
    end
end

function closeIfHidden(fig)
    if isgraphics(fig) && strcmpi(fig.Visible, "off")
        close(fig);
    end
end
