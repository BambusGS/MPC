function plotP11DisturbanceNoise(result, sim, displayFigures)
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

    titleText = sprintf("P11: %s model, %s MPC, %s, disturbances and noise (seed %d)", result.model, result.controller, result.backend, result.seed);
    timeMinutes = result.t / 60;
    fig = figure("Name", titleText, "Visible", visibility, "Position", [100, 100, 840, 690]);
    figCleanup = onCleanup(@() closeIfHidden(fig));
    tiledlayout(4, 1, "TileSpacing", "compact", "Padding", "compact");

    for j = 1:2
        ax = nexttile;
        plot(ax, timeMinutes, result.disturbance(:, j), "LineWidth", 1.2);
        ylabel(ax, sprintf("F%d disturbance [cm^3/s]", j + 2));
        title(ax, sprintf("Disturbance F%d", j + 2));
        grid(ax, "on");
    end

    for j = 1:2
        ax = nexttile;
        plot(ax, timeMinutes, result.measurementNoise(:, j), "LineWidth", 1.2);
        ylabel(ax, sprintf("Noise y%d [cm]", j));
        title(ax, sprintf("Measurement noise y%d", j));
        grid(ax, "on");
    end
    xlabel("Time [min]");
    sgtitle(titleText, "Interpreter", "none");

    tag = sprintf("problem11_%s_%s_%s_disturbance_noise.png", result.model, result.controller, result.backend);
    exportgraphics(fig, fullfile(sim.figureDirectory, tag), "Resolution", 400);
    delete(figCleanup);

end

function closeIfHidden(fig)
    if isgraphics(fig) && strcmpi(fig.Visible, "off")
        close(fig);
    end
end