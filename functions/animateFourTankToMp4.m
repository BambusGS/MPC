function outputPath = animateFourTankToMp4(result, sim, outputPath, totalDurationSec)
%ANIMATEFOURTANKTOMP4 Render an off-screen 24 FPS MP4 animation of a four-tank run.
%   outputPath = animateFourTankToMp4(result, sim)
%   outputPath = animateFourTankToMp4(result, sim, outputPath, totalDurationSec)

    matlabBlue = [0.0000, 0.4470, 0.7410];
    matlabOrange = [0.8500, 0.3250, 0.0980];
    matlabYellow = [0.9290, 0.6940, 0.1250];
    matlabPurple = [0.4940, 0.1840, 0.5560];
    limitColor = [0.50, 0.08, 0.18];

    fps = 24;

    if nargin < 4 || isempty(totalDurationSec)
        totalDurationSec = 20;
    end
    validateattributes(totalDurationSec, {'numeric'}, {'scalar', 'real', 'positive', 'finite'}, mfilename, 'totalDurationSec', 4);

    targetDir = "figures";
    if ~exist(targetDir, "dir")
        error("animateFourTankToMp4:MissingFiguresDir", "Required directory '%s' does not exist.", targetDir);
    end

    if nargin < 3 || isempty(outputPath)
        tag = sprintf("problem11_%s_%s_%s", result.model, result.controller, result.backend);
        outputPath = fullfile(targetDir, sprintf("%s_animation.mp4", tag));
    else
        outDir = fileparts(outputPath);
        if strlength(string(outDir)) == 0
            outputPath = fullfile(targetDir, outputPath);
        elseif ~strcmp(outDir, targetDir) && ~startsWith(outDir, targetDir + filesep)
            error("animateFourTankToMp4:InvalidOutputPath", "Output file must be saved inside '%s/'.", targetDir);
        end
    end

    tMin = result.t(:) / 60;
    nSteps = numel(tMin);
    if nSteps < 2
        error("animateFourTankToMp4:InsufficientData", "result.t must contain at least two time samples.");
    end

    gamma1 = extractGamma(sim, ["gamma1", "gamma"]);
    gamma2 = extractGamma(sim, ["gamma2", "gamma"]);
    [flowMin, flowMax] = getControllerPumpLimits(sim, result.controller);

    totalFrames = max(2, round(fps * totalDurationSec));
    sampleTimesMin = linspace(tMin(1), tMin(end), totalFrames);
    frameIndices = round(interp1(tMin, 1:nSteps, sampleTimesMin, "nearest", "extrap"));
    frameIndices = max(1, min(nSteps, frameIndices));

    heights = extractTankHeights(result, nSteps);
    refs = extractTankReferences(result, nSteps);
    maxH = max([1.0, max(heights(:)) * 1.15, max(refs(:)) * 1.15]);

    nPumpSteps = size(result.pumpFlow, 2);
    inputTimeMin = tMin(1:min(nSteps - 1, nPumpSteps));
    pumpFlows = result.pumpFlow(1:2, 1:numel(inputTimeMin));

    nDistSteps = size(result.disturbance, 1);
    distTimeMin = tMin(1:min(nSteps, nDistSteps));
    f3Series = result.disturbance(1:numel(distTimeMin), 1);
    f4Series = result.disturbance(1:numel(distTimeMin), 2);

    hasSlack = strcmp(result.controller, "P10");
    if hasSlack
        if ~isfield(result, "slack") || size(result.slack, 1) ~= 2 || size(result.slack, 2) ~= nSteps - 1
            error("animateFourTankToMp4:InvalidSlackData", "P10 animation requires two slack series with one value per control interval.");
        end
        if ~isfield(sim, "gamma") || ~isscalar(sim.gamma) || ~isfinite(sim.gamma) || sim.gamma < 0
            error("animateFourTankToMp4:MissingDeadband", "P10 animation requires a finite nonnegative sim.gamma.");
        end
        slackValues = result.slack;
        slackTimeMin = tMin(2:end);
        rightPanelY = [0.78, 0.54, 0.30, 0.06];
        rightPanelHeight = 0.17;
    else
        rightPanelY = [0.70, 0.39, 0.08];
        rightPanelHeight = 0.23;
    end

    titleText = problem11FigureTitle(result, sprintf("%s (seed %d) | animation", result.backend, result.seed));
    fig = figure("Name", titleText, "Visible", "off", "Color", "w", "Position", [80, 80, 1440, 800]);
    figCleanup = onCleanup(@() closeIfValid(fig));

    vw = VideoWriter(outputPath, "MPEG-4");
    vw.FrameRate = fps;
    vw.Quality = 92;
    open(vw);
    vwCleanup = onCleanup(@() closeWriterSafely(vw));

    % Left panel: large four-tank schematic beside the time-series panels
    axTanks = axes("Parent", fig, "Position", [0.02, 0.06, 0.48, 0.88]);
    hold(axTanks, "on");
    axis(axTanks, "equal");
    xlim(axTanks, [-0.6, 10.6]);
    ylim(axTanks, [0.0, 10.6]);
    axis(axTanks, "off");
    title(axTanks, titleText, "Interpreter", "none", "FontSize", 11);

    % Tank indices: 1=bottom-left (Tank 1), 2=bottom-right (Tank 2), 3=top-left (Tank 3), 4=top-right (Tank 4)
    tankBoxes = [
        1.8, 1.4, 2.2, 2.7;
        6.6, 1.4, 2.2, 2.7;
        1.8, 5.7, 2.2, 2.7;
        6.6, 5.7, 2.2, 2.7
    ];
    tankLabels = ["Tank 1", "Tank 2", "Tank 3", "Tank 4"];

    fillRects = gobjects(4, 1);
    readoutTexts = gobjects(4, 1);
    for k = 1:4
        bx = tankBoxes(k, :);
        fillRects(k) = rectangle(axTanks, "Position", [bx(1), bx(2), bx(3), 0.01], "FaceColor", [0.20, 0.58, 0.88], "EdgeColor", "none");
        rectangle(axTanks, "Position", bx, "FaceColor", "none", "EdgeColor", [0.15, 0.15, 0.15], "LineWidth", 2);
        text(axTanks, bx(1) + bx(3)/2, bx(2) + bx(4) + 0.30, tankLabels(k), "HorizontalAlignment", "center", "FontWeight", "bold", "FontSize", 10);
        readoutTexts(k) = text(axTanks, bx(1) + 0.5, bx(2) - 0.2, "", "HorizontalAlignment", "center", "FontSize", 9.5);
    end

    % Dashed reference lines across Tank 1 and Tank 2
    refLine1 = plot(axTanks, [tankBoxes(1, 1), tankBoxes(1, 1) + tankBoxes(1, 3)], [tankBoxes(1, 2), tankBoxes(1, 2)], "--", "Color", matlabOrange, "LineWidth", 1.5);
    refLine2 = plot(axTanks, [tankBoxes(2, 1), tankBoxes(2, 1) + tankBoxes(2, 3)], [tankBoxes(2, 2), tankBoxes(2, 2)], ":", "Color", matlabPurple, "LineWidth", 1.5);

    % Inter-tank gravity drain lines (top tanks -> bottom tanks)
    plot(axTanks, [2.9, 2.9], [4.1, 5.7], "k-", "LineWidth", 1.4);
    plot(axTanks, [7.7, 7.7], [4.1, 5.7], "k-", "LineWidth", 1.4);

    % F1 (left pump) feeds Tank 1 and routes up/over into Tank 4
    plot(axTanks, [1.0, 1.0], [0.7, 2.75], "-", "Color", matlabBlue, "LineWidth", 1.4);
    plot(axTanks, [1.0, 1.8], [2.75, 2.75], "-", "Color", matlabBlue, "LineWidth", 1.4);
    plot(axTanks, [1.0, 1.0, 8.3, 8.3], [2.75, 9.2, 9.2, 8.4], "--", "Color", matlabBlue, "LineWidth", 1.2);
    text(axTanks, 0.65, 1.7, "F1", "Color", matlabBlue, "FontWeight", "bold", "FontSize", 10, "HorizontalAlignment", "right");

    % F2 (right pump) feeds Tank 2 and routes up/over into Tank 3
    plot(axTanks, [9.6, 9.6], [0.7, 2.75], "-", "Color", matlabOrange, "LineWidth", 1.4);
    plot(axTanks, [9.6, 8.8], [2.75, 2.75], "-", "Color", matlabOrange, "LineWidth", 1.4);
    plot(axTanks, [9.6, 9.6, 2.4, 2.4], [2.75, 9.5, 9.5, 8.4], "--", "Color", matlabOrange, "LineWidth", 1.2);
    text(axTanks, 9.85, 1.7, "F2", "Color", matlabOrange, "FontWeight", "bold", "FontSize", 10, "HorizontalAlignment", "left");

    % 0-100% pump bar gauges next to F1 and F2
    gaugeF1Bg = rectangle(axTanks, "Position", [1.22, 1.0, 0.32, 1.4], "FaceColor", [0.92, 0.92, 0.92], "EdgeColor", [0.25, 0.25, 0.25], "LineWidth", 1.2);
    gaugeF1Fill = rectangle(axTanks, "Position", [1.22, 1.0, 0.32, 0.01], "FaceColor", matlabBlue, "EdgeColor", "none");
    gaugeF1Text = text(axTanks, 1.43, 0.72, "0%", "Color", matlabBlue, "FontWeight", "bold", "FontSize", 8.5, "HorizontalAlignment", "center");

    gaugeF2Bg = rectangle(axTanks, "Position", [9.05, 1.0, 0.32, 1.4], "FaceColor", [0.92, 0.92, 0.92], "EdgeColor", [0.25, 0.25, 0.25], "LineWidth", 1.2);
    gaugeF2Fill = rectangle(axTanks, "Position", [9.05, 1.0, 0.32, 0.01], "FaceColor", matlabOrange, "EdgeColor", "none");
    gaugeF2Text = text(axTanks, 9.22, 0.72, "0%", "Color", matlabOrange, "FontWeight", "bold", "FontSize", 8.5, "HorizontalAlignment", "center");

    if hasSlack
        slackGaugeBg = gobjects(2, 1);
        slackGaugeFill = gobjects(2, 1);
        slackGaugeText = gobjects(2, 1);
        slackGaugeX = [2.25, 6.75];
        slackColors = [matlabBlue; matlabYellow];
        for k = 1:2
            slackGaugeBg(k) = rectangle(axTanks, "Position", [slackGaugeX(k), 0.52, 1.3, 0.12], ...
                "FaceColor", [0.92, 0.92, 0.92], "EdgeColor", [0.25, 0.25, 0.25], "LineWidth", 0.8);
            slackGaugeFill(k) = rectangle(axTanks, "Position", [slackGaugeX(k), 0.52, 0.01, 0.12], ...
                "FaceColor", slackColors(k, :), "EdgeColor", "none");
            slackGaugeText(k) = text(axTanks, slackGaugeX(k) + 0.65, 0.76, sprintf("eta%d: --/10 cm", k), ...
                "Color", slackColors(k, :), "FontWeight", "bold", "FontSize", 8, "HorizontalAlignment", "center");
        end
    end

    % F3 and F4 enter Tank 3 and Tank 4 from the top
    plot(axTanks, [2.1, 2.1], [9.9, 8.4], "r-", "LineWidth", 1.5);
    plot(axTanks, [7.3, 7.3], [9.9, 8.4], "m-", "LineWidth", 1.5);
    text(axTanks, 2.1, 10.18, "F3", "Color", "r", "FontWeight", "bold", "FontSize", 10, "HorizontalAlignment", "center");
    text(axTanks, 7.3, 10.18, "F4", "Color", "m", "FontWeight", "bold", "FontSize", 10, "HorizontalAlignment", "center");

    clockText = text(axTanks, 5.2, 0.25, "", "HorizontalAlignment", "center", "FontWeight", "bold", "FontSize", 10.5);

    % Right top panel: Tank 1 & Tank 2 tracking vs reference
    axH = axes("Parent", fig, "Position", [0.56, rightPanelY(1), 0.41, rightPanelHeight]);
    hold(axH, "on");
    if hasSlack
        fill(axH, [tMin; flipud(tMin)], [refs(:, 1) + sim.gamma; flipud(refs(:, 1) - sim.gamma)], matlabBlue, "FaceAlpha", 0.10, "EdgeColor", "none", "HandleVisibility", "off");
        fill(axH, [tMin; flipud(tMin)], [refs(:, 2) + sim.gamma; flipud(refs(:, 2) - sim.gamma)], matlabYellow, "FaceAlpha", 0.10, "EdgeColor", "none", "HandleVisibility", "off");
    end
    plot(axH, tMin, result.trueHeights(:, 1), "-", "Color", matlabBlue, "LineWidth", 1.3, "DisplayName", "y1");
    plot(axH, tMin, result.reference(1, :), "--", "Color", matlabOrange, "LineWidth", 1.1, "DisplayName", "r1");
    plot(axH, tMin, result.trueHeights(:, 2), "-", "Color", matlabYellow, "LineWidth", 1.3, "DisplayName", "y2");
    plot(axH, tMin, result.reference(2, :), ":", "Color", matlabPurple, "LineWidth", 1.2, "DisplayName", "r2");
    cursorH = xline(axH, tMin(1), "r-", "LineWidth", 1.2, "HandleVisibility", "off");
    ylabel(axH, "Height [cm]");
    if hasSlack
        title(axH, "Controlled Levels, References & Deadband");
    else
        title(axH, "Controlled Levels & References");
    end
    legend(axH, "Location", "best", "NumColumns", 2);
    grid(axH, "on");

    % Right middle panel: applied pump flows
    axF = axes("Parent", fig, "Position", [0.56, rightPanelY(2), 0.41, rightPanelHeight]);
    hold(axF, "on");
    stairs(axF, inputTimeMin, pumpFlows(1, :), "-", "Color", matlabBlue, "LineWidth", 1.3, "DisplayName", "F1");
    stairs(axF, inputTimeMin, pumpFlows(2, :), "-", "Color", matlabOrange, "LineWidth", 1.3, "DisplayName", "F2");
    if isequal(flowMin(1), flowMin(2))
        yline(axF, flowMin(1), "--", "Color", limitColor, "LineWidth", 1.1, "DisplayName", "min");
    else
        yline(axF, flowMin(1), "--", "Color", limitColor, "LineWidth", 1.1, "DisplayName", "F1 min");
        yline(axF, flowMin(2), "--", "Color", limitColor, "LineWidth", 1.1, "DisplayName", "F2 min");
    end
    if isequal(flowMax(1), flowMax(2))
        yline(axF, flowMax(1), "--", "Color", limitColor, "LineWidth", 1.1, "DisplayName", "max");
    else
        yline(axF, flowMax(1), "--", "Color", limitColor, "LineWidth", 1.1, "DisplayName", "F1 max");
        yline(axF, flowMax(2), "--", "Color", limitColor, "LineWidth", 1.1, "DisplayName", "F2 max");
    end
    cursorF = xline(axF, tMin(1), "r-", "LineWidth", 1.2, "HandleVisibility", "off");
    ylabel(axF, "Flow [cm^3/s]");
    title(axF, "Manipulated Pump Flows");
    legend(axF, "Location", "best");
    grid(axF, "on");
    ylim(axF, [0, 600]);

    % Right bottom panel: F3 and F4 disturbance flows
    axD = axes("Parent", fig, "Position", [0.56, rightPanelY(3), 0.41, rightPanelHeight]);
    hold(axD, "on");
    stairs(axD, distTimeMin, f3Series, "r-", "LineWidth", 1.3, "DisplayName", "F3");
    stairs(axD, distTimeMin, f4Series, "m-", "LineWidth", 1.3, "DisplayName", "F4");
    cursorD = xline(axD, tMin(1), "r-", "LineWidth", 1.2, "HandleVisibility", "off");
    xlabel(axD, "Time [min]");
    ylabel(axD, "Flow [cm^3/s]");
    title(axD, "Top Disturbance Flows (F3 & F4)");
    legend(axD, "Location", "best");
    grid(axD, "on");

    if hasSlack
        axEta = axes("Parent", fig, "Position", [0.56, rightPanelY(4), 0.41, rightPanelHeight]);
        hold(axEta, "on");
        stairs(axEta, slackTimeMin, slackValues(1, :), "-", "Color", matlabBlue, "LineWidth", 1.3, "DisplayName", "eta1");
        stairs(axEta, slackTimeMin, slackValues(2, :), "-", "Color", matlabYellow, "LineWidth", 1.3, "DisplayName", "eta2");
        overLimit1 = slackValues(1, :) > 10;
        overLimit2 = slackValues(2, :) > 10;
        if any(overLimit1)
            plot(axEta, slackTimeMin(overLimit1), 10 * ones(1, sum(overLimit1)), "^", "Color", matlabBlue, "MarkerFaceColor", matlabBlue, "HandleVisibility", "off");
        end
        if any(overLimit2)
            plot(axEta, slackTimeMin(overLimit2), 10 * ones(1, sum(overLimit2)), "^", "Color", matlabYellow, "MarkerFaceColor", matlabYellow, "HandleVisibility", "off");
        end
        cursorEta = xline(axEta, tMin(1), "r-", "LineWidth", 1.2, "HandleVisibility", "off");
        xlabel(axEta, "Time [min]");
        ylabel(axEta, "Slack [cm]");
        title(axEta, "First-Step Planned Output Slack (0-10 cm)");
        legend(axEta, "Location", "best");
        grid(axEta, "on");
        ylim(axEta, [0, 10]);
        yticks(axEta, 0:2:10);
        if any(overLimit1) || any(overLimit2)
            text(axEta, 0.99, 0.90, "Triangles: >10 cm", "Units", "normalized", "HorizontalAlignment", "right", "VerticalAlignment", "top", "FontSize", 8);
        end
    end

    nextReportPct = 10;
    tStart = tic;

    for frameNumber = 1:numel(frameIndices)
        idx = frameIndices(frameNumber);
        nowMin = tMin(idx);
        uIdx = min(idx, size(result.pumpFlow, 2));

        for k = 1:4
            bx = tankBoxes(k, :);
            ratio = max(0.01, min(1.0, heights(idx, k) / maxH));
            fillRects(k).Position = [bx(1), bx(2), bx(3), bx(4) * ratio];
            readoutTexts(k).String = sprintf("%.1f cm", heights(idx, k));
        end

        refY1 = tankBoxes(1, 2) + tankBoxes(1, 4) * max(0.0, min(1.0, refs(idx, 1) / maxH));
        refY2 = tankBoxes(2, 2) + tankBoxes(2, 4) * max(0.0, min(1.0, refs(idx, 2) / maxH));
        refLine1.YData = [refY1, refY1];
        refLine2.YData = [refY2, refY2];

        pct1 = max(0, min(100, 100 * result.pumpFlow(1, uIdx) / flowMax(1)));
        pct2 = max(0, min(100, 100 * result.pumpFlow(2, uIdx) / flowMax(2)));

        bg1 = gaugeF1Bg.Position;
        gaugeF1Fill.Position = [bg1(1), bg1(2), bg1(3), max(0.01, bg1(4) * (pct1 / 100))];
        gaugeF1Text.String = sprintf("%.0f%%", pct1);

        bg2 = gaugeF2Bg.Position;
        gaugeF2Fill.Position = [bg2(1), bg2(2), bg2(3), max(0.01, bg2(4) * (pct2 / 100))];
        gaugeF2Text.String = sprintf("%.0f%%", pct2);

        if hasSlack
            etaNow = nan(2, 1);
            if idx > 1
                etaNow = slackValues(:, idx - 1);
            end
            for k = 1:2
                bg = slackGaugeBg(k).Position;
                if isfinite(etaNow(k))
                    fillFraction = min(max(etaNow(k), 0), 10) / 10;
                    slackGaugeText(k).String = sprintf("eta%d: %.1f/10 cm", k, etaNow(k));
                else
                    fillFraction = 0;
                    slackGaugeText(k).String = sprintf("eta%d: --/10 cm", k);
                end
                slackGaugeFill(k).Position = [bg(1), bg(2), max(0.01, bg(3) * fillFraction), bg(4)];
            end
        end

        clockText.String = sprintf("t = %.2f min  (\\gamma_1=%.2f, \\gamma_2=%.2f)", nowMin, gamma1, gamma2);

        cursorH.Value = nowMin;
        cursorF.Value = nowMin;
        cursorD.Value = nowMin;
        if hasSlack
            cursorEta.Value = nowMin;
        end

        drawnow;
        writeVideo(vw, getframe(fig));

        pctDone = 100 * (frameNumber / numel(frameIndices));
        if pctDone >= nextReportPct
            fprintf("Rendering animation: %d%% (%d/%d frames, %.1fs elapsed)\n", nextReportPct, frameNumber, numel(frameIndices), toc(tStart));
            nextReportPct = nextReportPct + 10;
        end
    end

    delete(vwCleanup);
    delete(figCleanup);
end

function refs = extractTankReferences(result, nSteps)
    refs = zeros(nSteps, 2);
    if ~isfield(result, "reference") || isempty(result.reference)
        return;
    end
    r = result.reference;
    if size(r, 1) == 2 && size(r, 2) >= nSteps
        refs(:, 1) = r(1, 1:nSteps).';
        refs(:, 2) = r(2, 1:nSteps).';
    elseif size(r, 2) == 2 && size(r, 1) >= nSteps
        refs = r(1:nSteps, 1:2);
    end
end

function [flowMin, flowMax] = getControllerPumpLimits(sim, controllerName)
    if ~isfield(sim, "controllerInputLimits") || ...
            ~isfield(sim.controllerInputLimits, controllerName)
        error("animateFourTankToMp4:MissingControllerLimits", ...
            "No pump-flow limits are configured for controller '%s'.", controllerName);
    end
    limits = sim.controllerInputLimits.(controllerName);
    if ~isfield(limits, "min") || ~isfield(limits, "max")
        error("animateFourTankToMp4:InvalidControllerLimits", ...
            "Controller '%s' must define minimum and maximum pump flows.", controllerName);
    end

    flowMin = limits.min(:);
    flowMax = limits.max(:);
    if ~isnumeric(flowMin) || ~isnumeric(flowMax) || ...
            numel(flowMin) ~= 2 || numel(flowMax) ~= 2 || ...
            any(~isfinite(flowMin)) || any(~isfinite(flowMax)) || ...
            any(flowMin > flowMax) || any(flowMax <= 0)
        error("animateFourTankToMp4:InvalidControllerLimits", ...
            "Controller '%s' must define two valid minimum and maximum pump flows.", controllerName);
    end
end

function gammaVal = extractGamma(sim, fieldNames)
    if isstruct(sim)
        for name = fieldNames
            if isfield(sim, name) && ~isempty(sim.(name))
                gammaVal = sim.(name);
                return;
            end
        end
        if isfield(sim, "modelParams") && isstruct(sim.modelParams)
            for name = fieldNames
                if isfield(sim.modelParams, name) && ~isempty(sim.modelParams.(name))
                    gammaVal = sim.modelParams.(name);
                    return;
                end
            end
        end
    end
    error("animateFourTankToMp4:MissingGamma", "Could not find gamma parameter in sim struct.");
end

function heights = extractTankHeights(result, nSteps)
    heights = zeros(nSteps, 4);
    nCols = min(4, size(result.trueHeights, 2));
    heights(:, 1:nCols) = result.trueHeights(1:nSteps, 1:nCols);
end

function closeIfValid(fig)
    if isgraphics(fig)
        close(fig);
    end
end

function closeWriterSafely(vw)
    if isvalid(vw)
        close(vw);
    end
end