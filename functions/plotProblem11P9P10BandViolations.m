function plotProblem11P9P10BandViolations(p9Result, p10Result, sim, displayFigures, stepCase)
%PLOTPROBLEM11P9P10BANDVIOLATIONS Compare realized output excursions beyond the deadband.

if nargin < 4
    displayFigures = false;
end
if nargin < 5
    stepCase = "comparison";
end
if ~strcmp(p9Result.controller, "P9") || ~strcmp(p10Result.controller, "P10")
    error("plotProblem11P9P10BandViolations:controllerMismatch", "Inputs must be P9 and P10 results, in that order.");
end
if ~strcmp(p9Result.model, p10Result.model) || ~strcmp(p9Result.backend, p10Result.backend) || ~isequal(p9Result.t, p10Result.t) || ~isequal(p9Result.reference, p10Result.reference)
    error("plotProblem11P9P10BandViolations:incompatibleResults", "P9 and P10 results must share a model, backend, time vector, and reference.");
end
if ~isfield(sim, "gamma") || ~isscalar(sim.gamma) || ~isfinite(sim.gamma) || sim.gamma < 0
    error("plotProblem11P9P10BandViolations:invalidDeadband", "sim.gamma must be a finite nonnegative scalar.");
end
expectedOutputSize = [2, numel(p9Result.t)];
if ~isequal(size(p9Result.output), expectedOutputSize) || ~isequal(size(p10Result.output), expectedOutputSize) || ~isequal(size(p9Result.reference), expectedOutputSize)
    error("plotProblem11P9P10BandViolations:outputDimensions", "Results must contain two output trajectories matching the time vector.");
end
if ~exist(sim.figureDirectory, "dir")
    mkdir(sim.figureDirectory);
end

p9Violation = max(abs(p9Result.output - p9Result.reference) - sim.gamma, 0);
p10Violation = max(abs(p10Result.output - p10Result.reference) - sim.gamma, 0);
timeMinutes = p9Result.t(:) / 60;
visibility = "off";
if displayFigures
    visibility = "on";
end
caseLabel = strrep(char(stepCase), "_", " ");

fig = figure("Name", sprintf("P9 vs P10 output-band violations | %s", caseLabel), "Visible", visibility, "Position", [100, 100, 840, 690]);
figCleanup = onCleanup(@() closeIfHidden(fig));
tiledlayout(2, 1, "TileSpacing", "compact", "Padding", "compact");
controllerColors = [0.0000, 0.4470, 0.7410; 0.8500, 0.3250, 0.0980];

for outputIndex = 1:2
    ax = nexttile;
    hold(ax, "on");
    plot(ax, timeMinutes, p9Violation(outputIndex, :).', "-", "Color", controllerColors(1, :), "LineWidth", 1.4, "DisplayName", "P9")
    plot(ax, timeMinutes, p10Violation(outputIndex, :).', "--", "Color", controllerColors(2, :), "LineWidth", 1.4, "DisplayName", "P10");
    ylabel(ax, "Violation [cm]");
    xlabel(ax, "Time [min]");
    title(ax, sprintf("Tank y%d", outputIndex));
    maximumViolation = max([p9Violation(outputIndex, :), p10Violation(outputIndex, :)]);
    ylim(ax, [0, max(0.1, 1.1 * maximumViolation)]);
    legend(ax, "Location", "best");
    grid(ax, "on");
end

titleText = sprintf("%s: P9 vs P10 deadband violations (%s)", p9Result.model, caseLabel);
sgtitle(titleText, "Interpreter", "none");
fileTag = sprintf("problem11_%s_%s_p9_p10_%s_band_violations.png", p9Result.model, p9Result.backend, char(stepCase));
exportgraphics(fig, fullfile(sim.figureDirectory, fileTag), "Resolution", 400);
delete(figCleanup);
end

function closeIfHidden(fig)
if isgraphics(fig) && strcmpi(fig.Visible, "off")
    close(fig);
end
end
