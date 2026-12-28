function plotProblem11MonteCarlo(results, sim, displayFigures)
    if nargin < 3
        displayFigures = false;
    end
    if isempty(results)
        error("plotProblem11MonteCarlo:emptyResults", "At least one Monte Carlo result is required.");
    end
    if ~exist(sim.figureDirectory, "dir")
        mkdir(sim.figureDirectory);
    end

    nRuns = numel(results);
    firstResult = results{1};
    titleText = problem11FigureTitle(firstResult, sprintf("%s (%d runs) | Monte Carlo trajectories", firstResult.backend, nRuns));
    nOutputs = size(firstResult.output, 1);
    nInputs = size(firstResult.pumpFlow, 1);
    nSamples = size(firstResult.output, 2);
    nInputSamples = size(firstResult.pumpFlow, 2);
    outputRuns = zeros(nRuns, nOutputs, nSamples);
    inputRuns = zeros(nRuns, nInputs, nInputSamples);
    for runIndex = 1:nRuns
        outputRuns(runIndex, :, :) = reshape(results{runIndex}.output, 1, nOutputs, nSamples);
        inputRuns(runIndex, :, :) = reshape(results{runIndex}.pumpFlow, 1, nInputs, nInputSamples);
    end

    visibility = "off";
    if displayFigures
        visibility = "on";
    end
    tag = sprintf("problem11_%s_%s_%s_monte_carlo", firstResult.model, firstResult.controller, firstResult.backend);
    wineRed = [0.50, 0.08, 0.18];
    bandColor = [0.70, 0.82, 0.94];
    runColor = [0.55, 0.63, 0.72];
    [flowMin, flowMax] = pumpFlowLimits(firstResult, sim);

    fig = figure("Name", titleText, "Visible", visibility, "Position", [100, 100, 840, 690]);
    figCleanup = onCleanup(@() closeIfHidden(fig));
    tiledlayout(4, 1, "TileSpacing", "compact", "Padding", "compact");
    outputTime = sim.t(1:nSamples) / 60;
    inputTime = sim.t(1:nInputSamples) / 60;

    for signalIndex = 1:nOutputs
        ax = nexttile;
        samples = reshape(outputRuns(:, signalIndex, :), nRuns, nSamples);
        [lower, upper] = empiricalInterval(samples);
        fill(ax, [outputTime; flipud(outputTime)], [lower(:); flipud(upper(:))], bandColor, "EdgeColor", "none", "FaceAlpha", 0.45, "DisplayName", "95% run-to-run interval");
        hold(ax, "on");
        for runIndex = 1:nRuns
            plot(ax, outputTime, samples(runIndex, :).', "Color", runColor, "LineWidth", 0.6, "HandleVisibility", "off");
        end
        plot(ax, outputTime, mean(samples, 1).', "b-", "LineWidth", 1.5, "DisplayName", "Mean");
        plot(ax, outputTime, firstResult.reference(signalIndex, :).', "--", "Color", [0.4660, 0.6740, 0.1880], "LineWidth", 1.1, "DisplayName", "Reference");
        ylabel(ax, outputLabel(firstResult, signalIndex));
        title(ax, sprintf("Output y%d", signalIndex));
        legend(ax, "Location", "best");
        grid(ax, "on");
    end

    nominalInput = [sim.F1; sim.F2];
    for signalIndex = 1:nInputs
        ax = nexttile;
        samples = reshape(inputRuns(:, signalIndex, :), nRuns, nInputSamples);
        [lower, upper] = empiricalInterval(samples);
        fill(ax, [inputTime; flipud(inputTime)], [lower(:); flipud(upper(:))], bandColor, "EdgeColor", "none", "FaceAlpha", 0.45, "DisplayName", "95% run-to-run interval");
        hold(ax, "on");
        for runIndex = 1:nRuns
            plot(ax, inputTime, samples(runIndex, :).', "Color", runColor, "LineWidth", 0.6, "HandleVisibility", "off");
        end
        plot(ax, inputTime, mean(samples, 1).', "b-", "LineWidth", 1.5, "DisplayName", "Mean");
        yline(ax, flowMin(signalIndex), "--", "Color", wineRed, "LineWidth", 1.2, "DisplayName", "min");
        yline(ax, flowMax(signalIndex), "--", "Color", wineRed, "LineWidth", 1.2, "DisplayName", "max");
        ylabel(ax, sprintf("F%d [cm^3/s]", signalIndex));
        title(ax, sprintf("Pump F%d", signalIndex));
        legend(ax, "Location", "best");
        grid(ax, "on");
    end
    xlabel("Time [min]");
    sgtitle(titleText, "Interpreter", "none");
    trajectoryPath = fullfile(sim.figureDirectory, sprintf("%s_trajectories.png", tag));
    print(fig, trajectoryPath, '-dpng', '-r400');
    delete(figCleanup);

    [eventTimes, eventLabels] = getEventTimes(sim);
    for eventIndex = 1:numel(eventTimes)
        outputIndex = nearestIndex(sim.t(1:nSamples), eventTimes(eventIndex));
        inputIndex = min(outputIndex, nInputSamples);
        actualTime = sim.t(outputIndex);
        distributionTitle = problem11FigureTitle(firstResult, sprintf("%s (%d runs) | output and input distributions at %s", firstResult.backend, nRuns, char(eventLabels(eventIndex))));
        fig = figure("Name", distributionTitle, "Visible", visibility, "Position", [100, 100, 840, 690]);
        figCleanup = onCleanup(@() closeIfHidden(fig));
        tiledlayout(2, 2, "TileSpacing", "compact", "Padding", "compact");

        for signalIndex = 1:nOutputs
            ax = nexttile;
            histogram(ax, squeeze(outputRuns(:, signalIndex, outputIndex)), "Normalization", "probability");
            xlabel(ax, outputLabel(firstResult, signalIndex));
            ylabel(ax, "Probability");
            title(ax, sprintf("y%d: %s (t = %.1f min)", signalIndex, char(eventLabels(eventIndex)), actualTime / 60));
            grid(ax, "on");
        end

        for signalIndex = 1:nInputs
            ax = nexttile;
            histogram(ax, squeeze(inputRuns(:, signalIndex, inputIndex)), "Normalization", "probability");
            hold(ax, "on");
            xline(ax, flowMin(signalIndex), "--", "Color", wineRed, "LineWidth", 1.2, "DisplayName", "min");
            xline(ax, flowMax(signalIndex), "--", "Color", wineRed, "LineWidth", 1.2, "DisplayName", "max");
            xlabel(ax, sprintf("F%d [cm^3/s]", signalIndex));
            ylabel(ax, "Probability");
            title(ax, sprintf("F%d: %s (t = %.1f min)", signalIndex, char(eventLabels(eventIndex)), actualTime / 60));
            legend(ax, "Location", "best");
            grid(ax, "on");
        end
        sgtitle(distributionTitle, "Interpreter", "none");
        eventTag = regexprep(char(eventLabels(eventIndex)), "[^a-zA-Z0-9]+", "_");
        distributionPath = fullfile(sim.figureDirectory, sprintf("%s_%s.png", tag, eventTag));
        print(fig, distributionPath, '-dpng', '-r400');
        delete(figCleanup);
    end
end

function [lower, upper] = empiricalInterval(samples)
    ordered = sort(samples, 1);
    lower = empiricalPercentile(ordered, 0.025);
    upper = empiricalPercentile(ordered, 0.975);
end

function value = empiricalPercentile(ordered, probability)
    nRuns = size(ordered, 1);
    rank = 1 + (nRuns - 1) * probability;
    lowerIndex = floor(rank);
    upperIndex = ceil(rank);
    fraction = rank - lowerIndex;
    value = (1 - fraction) * ordered(lowerIndex, :) + fraction * ordered(upperIndex, :);
end

function [times, labels] = getEventTimes(sim)
    times = sim.t(1);
    labels = "Start";
    if isfield(sim, "unknownStepTime") && sim.unknownStepTime >= sim.t(1) && sim.unknownStepTime <= sim.t(end)
        times(end + 1) = max(sim.t(1), sim.unknownStepTime - sim.Ts);
        labels(end + 1) = "Before unannounced step";
        times(end + 1) = sim.unknownStepTime;
        labels(end + 1) = "After unannounced step";
    end
    if isfield(sim, "knownStepTime") && sim.knownStepTime >= sim.t(1) && sim.knownStepTime <= sim.t(end)
        times(end + 1) = max(sim.t(1), sim.knownStepTime - sim.Ts);
        labels(end + 1) = "Before known step";
        times(end + 1) = sim.knownStepTime;
        labels(end + 1) = "After known step";
    end
    times(end + 1) = sim.t(end);
    labels(end + 1) = "End";
end

function index = nearestIndex(time, target)
    [~, index] = min(abs(time - target));
end

function label = outputLabel(result, index)
    if isfield(result, "outputMode") && result.outputMode == "deviation"
        label = sprintf("\\Delta y%d [cm]", index);
    else
        label = sprintf("y%d [cm]", index);
    end
end

function [flowMin, flowMax] = pumpFlowLimits(result, sim)
    if any(strcmp(result.controller, ["P9", "P10"]))
        flowMin = sim.inputMin(:);
        flowMax = sim.inputMax(:);
    else
        flowMin = sim.physicalInputMin(:);
        flowMax = sim.physicalInputMax(:);
    end
end

function closeIfHidden(fig)
    if isgraphics(fig) && strcmpi(fig.Visible, "off")
        close(fig);
    end
end
