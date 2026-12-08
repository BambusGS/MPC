function plotProblem11Run(result, sim, displayFigures)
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

    titleText = sprintf("P11: %s model, %s MPC, %s, single CL run (seed %d)", ...
        result.model, result.controller, result.backend, result.seed);
    timeMinutes = result.t / 60;
    inputTimeMinutes = timeMinutes(1:end - 1);
    nominalFlows = [sim.F1; sim.F2];
    outputNames = ["Tank 1", "Tank 2"];

    % Figure 1: Tank heights and pump flows
    fig1 = figure("Name", titleText, "Visible", visibility, "Position", [100, 100, 1100, 900]);
    tiledlayout(4, 1, "TileSpacing", "compact", "Padding", "compact");

    for j = 1:2
        nexttile;
        plot(timeMinutes, result.trueHeights(:, j), "LineWidth", 1.4);
        hold on;
        plot(timeMinutes, result.reference(j, :).', "--", "LineWidth", 1.2);
        ylabel(sprintf("h%d [cm]", j));
        title(outputNames(j));
        legend("True height", "Reference", "Location", "best");
        grid on;
    end

    for j = 1:2
        nexttile;
        stairs(inputTimeMinutes, result.pumpFlow(j, :).', "LineWidth", 1.4);
        hold on;
        requestedFlow = nominalFlows(j) + result.inputDeviation(j, :).';
        stairs(inputTimeMinutes, requestedFlow, ":", "Color", [0, 0.3352, 0.5557], "LineWidth", 1.3);
        yline(nominalFlows(j), "--", "Nominal");
        ylabel(sprintf("F%d [cm^3/s]", j));
        title(sprintf("Pump %d", j));
        legend("Applied flow", "Controller request", "Nominal", "Location", "best");
        grid on;
    end
    xlabel("Time [min]");
    sgtitle(titleText);

    % Add the P5 tank-height estimate plot when P5 model creation is enabled.

    % Figure 2: Disturbances and measurement noise
    fig2Title = titleText + " (disturbances & noise)";
    fig2 = figure("Name", fig2Title, "Visible", visibility, "Position", [100, 100, 1100, 900]);
    tiledlayout(4, 1, "TileSpacing", "compact", "Padding", "compact");

    for j = 1:2
        nexttile;
        plot(timeMinutes, result.disturbance(:, j), "LineWidth", 1.2);
        ylabel(sprintf("F%d disturbance [cm^3/s]", j + 2));
        title(sprintf("Disturbance F%d", j + 2));
        grid on;
    end

    for j = 1:2
        nexttile;
        plot(timeMinutes, result.measurementNoise(:, j), "LineWidth", 1.2);
        ylabel(sprintf("Noise y%d [cm]", j));
        title(sprintf("Measurement noise y%d", j));
        grid on;
    end
    xlabel("Time [min]");
    sgtitle(fig2Title);

    % Create tag near the end and save figures
    tag = sprintf("problem11_%s_%s_%s", result.model, result.controller, result.backend);
    saveFigure(fig1, fullfile(sim.figureDirectory, sprintf("%s_single_run.png", tag)));
    saveFigure(fig2, fullfile(sim.figureDirectory, sprintf("%s_disturbance_noise.png", tag)));

    % Add P10 dead-band and slack plots here when its controller is implemented.
end

function saveFigure(fig, path)
    exportgraphics(fig, path, "Resolution", 400);
    if strcmpi(fig.Visible, "off")
        close(fig);
    end
end