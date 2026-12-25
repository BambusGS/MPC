function plotP10SoftConstraints(result, sim, displayFigures, compareResult)
%PLOTP10SOFTCONSTRAINTS Plot the output dead-zone and first-step slack.

if nargin < 3
    displayFigures = false;
end
if nargin < 4
    compareResult = [];
end
if ~isempty(compareResult) && (~isequal(result.t, compareResult.t) || ~isequal(result.reference, compareResult.reference))
    error("plotP10SoftConstraints:incompatibleResults", "Compared runs must use the same time and reference trajectories.");
end
if ~isfield(result, "slack")
    error("plotP10SoftConstraints:missingSlack", "The result must contain the planned P10 slack.");
end
if ~exist(sim.figureDirectory, "dir")
    mkdir(sim.figureDirectory);
end

visibility = "off";
if displayFigures
    visibility = "on";
end
matlabBlue = [0.0000, 0.4470, 0.7410];
matlabOrange = [0.8500, 0.3250, 0.0980];
matlabYellow = [0.9290, 0.6940, 0.1250];
matlabPurple = [0.4940, 0.1840, 0.5560];
outputColors = [matlabBlue; matlabYellow];
referenceColors = [matlabOrange; matlabPurple];
timeMinutes = result.t(:)' / 60;
inputTimeMinutes = result.t(2:end)' / 60;
fig = figure("Name", sprintf("%s P10 soft output constraints", result.model), "Visible", visibility, "Position", [100, 100, 840, 690]);
tiledlayout(2, 1, "TileSpacing", "compact", "Padding", "compact");

ax = nexttile;
hold(ax, "on");
for outputIndex = 1:size(result.output, 1)
    reference = result.reference(outputIndex, :);
    bandLabel = "";
    bandVisibility = "off";
    if outputIndex == 1
        bandLabel = "Soft deadband";
        bandVisibility = "on";
    end
    fill(ax, [timeMinutes, fliplr(timeMinutes)], [reference + sim.gamma, fliplr(reference - sim.gamma)], outputColors(outputIndex, :), "FaceAlpha", 0.12, "EdgeColor", "none", "DisplayName", bandLabel, "HandleVisibility", bandVisibility);
end
for outputIndex = 1:size(result.output, 1)
    referenceColor = referenceColors(outputIndex, :);
    outputColor = outputColors(outputIndex, :);
    referenceStyle = "--";
    if outputIndex == 2
        referenceStyle = ":";
    end
    plot(ax, timeMinutes, result.output(outputIndex, :), "-", "Color", outputColor, "LineWidth", 1.4, "DisplayName", sprintf("y%d%s", outputIndex, char(runLabel(1, compareResult))));
    plot(ax, timeMinutes, result.reference(outputIndex, :), referenceStyle, "Color", referenceColor, "LineWidth", 1.2, "DisplayName", sprintf("r%d", outputIndex));
    if ~isempty(compareResult)
        plot(ax, timeMinutes, compareResult.output(outputIndex, :), ":", "Color", outputColor, "LineWidth", 1.4, "DisplayName", sprintf("y%d%s", outputIndex, char(runLabel(2, compareResult))));
    end
end
if isfield(result, "outputMode") && result.outputMode == "deviation"
    ylabel(ax, "\Delta y [cm]");
else
    ylabel(ax, "Height [cm]");
end
title(ax, "Tank Heights and References");
legend(ax, "Location", "best");
grid(ax, "on");

ax = nexttile;
hold(ax, "on");
for outputIndex = 1:size(result.slack, 1)
    stairs(ax, inputTimeMinutes, result.slack(outputIndex, :), "-", "Color", outputColors(outputIndex, :), "LineWidth", 1.4, "DisplayName", sprintf("\\eta_%d%s", outputIndex, char(runLabel(1, compareResult))));
    if ~isempty(compareResult)
        stairs(ax, inputTimeMinutes, compareResult.slack(outputIndex, :), ":", "Color", outputColors(outputIndex, :), "LineWidth", 1.4, "DisplayName", sprintf("\\eta_%d%s", outputIndex, char(runLabel(2, compareResult))));
    end
end
xlabel(ax, "Time [min]");
ylabel(ax, "Slack [cm]");
title(ax, "First-Step Output Slack");
legend(ax, "Location", "best");
grid(ax, "on");

if strcmp(result.backend, "nominal")
    filePrefix = "problem10";
else
    filePrefix = "problem11";
end
if isempty(compareResult)
    fileTag = sprintf("%s_%s_%s_%s_soft_constraints", filePrefix, result.model, result.controller, result.backend);
else
    fileTag = sprintf("%s_%s_%s_%s_known_vs_unknown_soft_constraints", filePrefix, result.model, result.controller, result.backend);
end
sgtitle(sprintf("%s: P10 soft output constraints", result.model), "Interpreter", "none");
exportgraphics(fig, fullfile(sim.figureDirectory, sprintf("%s.png", fileTag)), "Resolution", 400);
if ~displayFigures
    close(fig);
end
end

function label = runLabel(index, compareResult)
if isempty(compareResult)
    label = "";
elseif index == 1
    label = " (steps known)";
else
    label = " (steps unknown)";
end
end
