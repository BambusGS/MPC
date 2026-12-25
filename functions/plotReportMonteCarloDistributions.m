function plotReportMonteCarloDistributions(sets, sim, opts)
%PLOTREPORTMONTECARLODISTRIBUTIONS Level and pump-flow distributions over the
% Monte Carlo runs at fixed times after the reference steps.
%
% One figure with one row per signal (h1, h2, F1, F2) and one column per
% event (opts.delay seconds after the unannounced and after the known step).
% Every set (controller) is drawn as a semi-transparent histogram with
% common bin edges, so the controllers can be compared directly.
%
% sets: struct array as for plotReportMonteCarlo (label, color, t, levels, pumps)
% opts: file (png path), delay [s] (default 60), visible (default false)

    if nargin < 3
        opts = struct();
    end
    delay = 60;
    if isfield(opts, "delay") && ~isempty(opts.delay), delay = opts.delay; end
    visible = isfield(opts, "visible") && opts.visible;

    eventTimes = [];
    eventLabels = strings(0);
    if isfield(sim, "unknownStepTime")
        eventTimes(end + 1) = sim.unknownStepTime + delay;
        eventLabels(end + 1) = sprintf("%g min after the unannounced step", delay / 60);
    end
    if isfield(sim, "knownStepTime")
        eventTimes(end + 1) = sim.knownStepTime + delay;
        eventLabels(end + 1) = sprintf("%g min after the known step", delay / 60);
    end

    signals = ["level1", "level2", "pump1", "pump2"];
    nRows = numel(signals);
    nCols = numel(eventTimes);
    fig = figure("Visible", onOff(visible), "Units", "centimeters", ...
        "Position", [2, 2, 16, 2.5 + 4.2 * nRows], "Color", "w");
    layout = tiledlayout(fig, nRows, nCols, "TileSpacing", "compact", "Padding", "compact");
    limitColor = [0.45, 0.45, 0.45];
    legendHandles = gobjects(0);

    t = sets(1).t(:).';
    for row = 1:nRows
        kind = extractBefore(signals(row), strlength(signals(row)));
        i = str2double(extractAfter(signals(row), strlength(signals(row)) - 1));
        for col = 1:nCols
            ax = nexttile(layout);
            hold(ax, "on"); grid(ax, "on"); box(ax, "on");
            [~, k] = min(abs(t - eventTimes(col)));
            samples = cell(1, numel(sets));
            for s = 1:numel(sets)
                if kind == "level"
                    samples{s} = sets(s).levels(:, k, i);
                else
                    samples{s} = sets(s).pumps(:, min(k, size(sets(s).pumps, 2)), i);
                end
            end
            allSamples = vertcat(samples{:});
            edges = linspace(min(allSamples), max(allSamples), 26);
            if edges(1) == edges(end), edges = edges(1) + [-0.5, 0.5]; end
            for s = 1:numel(sets)
                h = histogram(ax, samples{s}, edges, "Normalization", "probability", ...
                    "FaceColor", sets(s).color, "FaceAlpha", 0.45, "EdgeColor", "none");
                if row == 1 && col == 1, legendHandles(end + 1) = h; end %#ok<AGROW>
            end
            if kind == "level"
                r = sets(1).reference(i, k);
                hRef = xline(ax, r, "k--", "LineWidth", 1.0);
                if row == 1 && col == 1, legendHandles(end + 1) = hRef; end %#ok<AGROW>
                xlabel(ax, sprintf("h_%d [cm]", i));
            else
                hLim = xline(ax, [sim.inputMin(i), sim.inputMax(i)], "--", "Color", limitColor, "LineWidth", 0.9);
                hLim = hLim(1);
                xlabel(ax, sprintf("F_%d [cm^3/s]", i));
                xl = xlim(ax);
                xlim(ax, [min(xl(1), sim.inputMin(i) - 20), max(xl(2), sim.inputMax(i) + 20)]);
            end
            if col == 1
                ylabel(ax, "Probability");
            end
            if row == 1
                title(ax, eventLabels(col), "FontWeight", "normal");
            end
        end
    end

    legendText = [string({sets.label}), "reference"];
    if exist("hLim", "var")
        legendHandles(end + 1) = hLim;
        legendText(end + 1) = "P9/P10 input limits";
    end
    lgd = legend(nexttile(layout, 1), legendHandles, legendText, "Orientation", "horizontal", ...
        "NumColumns", min(5, numel(legendText)));
    lgd.Layout.Tile = "north";

    if isfield(opts, "file") && strlength(string(opts.file)) > 0
        outFolder = fileparts(opts.file);
        if strlength(outFolder) > 0 && ~exist(outFolder, "dir"), mkdir(outFolder); end
        exportgraphics(fig, opts.file, "Resolution", 300);
    end
    if ~visible
        close(fig);
    end
end

function s = onOff(flag)
    if flag, s = "on"; else, s = "off"; end
end
