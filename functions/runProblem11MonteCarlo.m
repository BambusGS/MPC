function summary = runProblem11MonteCarlo(p, sim, models, controllerConfigs, displayFigures)
    if nargin < 5
        displayFigures = false;
    end
    nRows = numel(models) * numel(sim.backends) * numel(sim.controllers) * sim.monteCarloRuns;
    rowTemplate = struct("Model", "", "Controller", "", "Backend", "", "Seed", 0, "IAE_Tank1", 0, "IAE_Tank2", 0, "RMSE_Tank1", 0, "RMSE_Tank2", 0, "PeakError_Tank1", 0, "PeakError_Tank2", 0, "InputEffort_F1", 0, "InputEffort_F2", 0, "InputViolationCount", 0, "MaxInputViolation", 0, "SoftSlackIntegral", 0, "PeakSoftSlack", 0);
    rows = repmat(rowTemplate, nRows, 1);
    statisticsRows = cell(0, 8);
    rowIndex = 0;

    nextProgressPct = 10;
    tStart = tic;

    for modelIndex = 1:numel(models)
        model = models(modelIndex);
        for controllerIndex = 1:numel(sim.controllers)
            controller = controllerConfigs(modelIndex, controllerIndex);
            for backendIndex = 1:numel(sim.backends)
                backend = sim.backends(backendIndex);
                metricRows = zeros(sim.monteCarloRuns, 9);
                runResults = cell(sim.monteCarloRuns, 1);
                for trial = 1:sim.monteCarloRuns
                    seed = sim.randomSeed + trial - 1;
                    result = runClosedLoopSimulation(p, sim, model, controller, backend, seed);
                    runResults{trial} = result;
                    metrics = result.metrics;

                    rowIndex = rowIndex + 1;
                    rows(rowIndex).Model = char(model.name);
                    rows(rowIndex).Controller = char(controller.name);
                    rows(rowIndex).Backend = char(backend);
                    rows(rowIndex).Seed = seed;
                    rows(rowIndex).IAE_Tank1 = metrics.iae(1);
                    rows(rowIndex).IAE_Tank2 = metrics.iae(2);
                    rows(rowIndex).RMSE_Tank1 = metrics.rmse(1);
                    rows(rowIndex).RMSE_Tank2 = metrics.rmse(2);
                    rows(rowIndex).PeakError_Tank1 = metrics.peakError(1);
                    rows(rowIndex).PeakError_Tank2 = metrics.peakError(2);
                    rows(rowIndex).InputEffort_F1 = metrics.inputEffort(1);
                    rows(rowIndex).InputEffort_F2 = metrics.inputEffort(2);
                    rows(rowIndex).InputViolationCount = metrics.inputViolationCount;
                    rows(rowIndex).MaxInputViolation = metrics.maxInputViolation;
                    rows(rowIndex).SoftSlackIntegral = metrics.totalSlackIntegral;
                    rows(rowIndex).PeakSoftSlack = metrics.peakSlack;
                    metricRows(trial, :) = [sum(metrics.iae), mean(metrics.rmse), sum(metrics.peakError), sum(metrics.inputEffort), metrics.inputViolationCount, metrics.maxInputViolation, metrics.totalSlackIntegral, metrics.peakSlack, seed];

                    pctDone = 100 * rowIndex / nRows;
                    if pctDone >= nextProgressPct
                        fprintf("Monte Carlo progress: %d%% (%d/%d scenarios, %.1fs elapsed).\n", nextProgressPct, rowIndex, nRows, toc(tStart));
                        nextProgressPct = nextProgressPct + 10;
                    end
                end

                plotProblem11MonteCarlo(runResults, sim, displayFigures);
                plotMonteCarloHistograms(metricRows, model.name, controller.name, backend, sim, displayFigures);
                partial = struct2table(rows(1:rowIndex));
                statisticsRows = appendStatistics(statisticsRows, metricRows, model.name, controller.name, backend);
                statistics = cell2table(statisticsRows, 'VariableNames', {'Model', 'Controller', 'Backend', 'Metric', 'Mean', 'Median', 'Std', 'P95'});
                save(fullfile(sim.figureDirectory, "problem11_monte_carlo_checkpoint.mat"), "partial", "statistics", "sim");
                writetable(partial, fullfile(sim.figureDirectory, "problem11_monte_carlo_checkpoint.csv"));
            end
        end
    end

    summary = struct2table(rows);
    statistics = cell2table(statisticsRows, 'VariableNames', {'Model', 'Controller', 'Backend', 'Metric', 'Mean', 'Median', 'Std', 'P95'});
    if ~exist(sim.figureDirectory, "dir")
        mkdir(sim.figureDirectory);
    end
    save(fullfile(sim.figureDirectory, "problem11_monte_carlo_metrics.mat"), "summary", "statistics", "sim");
    writetable(summary, fullfile(sim.figureDirectory, "problem11_monte_carlo_metrics.csv"));
    writetable(statistics, fullfile(sim.figureDirectory, "problem11_monte_carlo_statistics.csv"));
end

function plotMonteCarloHistograms(metricRows, modelName, controllerName, backend, sim, displayFigures)
    if displayFigures
        visibility = "on";
    else
        visibility = "off";
    end
    metricNames = ["tracking_iae", "tracking_rmse", "peak_error", "input_effort", "input_violation_count", "max_input_violation", "soft_slack_integral", "peak_soft_slack"];
    metricLabels = ["Sum of IAE [cm s]", "Mean RMSE [cm]", "Sum of peak errors [cm]", "Input effort [(cm^3/s)^2 s]", "Input violation count", "Maximum input violation [cm^3/s]", "Total optimized slack [cm s]", "Peak optimized slack [cm]"];
    plotReasons = ["Output Tracking Err. (IAE)", "Output Tracking Err. (RMSE)", "Peak Output Err.", "Input Effort", "Input Violations", "Max Input Violation", "Optimized Slack Integral", "Peak Optimized Slack"];
    if ~exist(sim.figureDirectory, "dir")
        mkdir(sim.figureDirectory);
    end
    titleResult = struct("model", modelName, "controller", controllerName, "backend", backend);
    if string(controllerName) == "P10"
        metricIndices = 1:numel(metricNames);
    else
        metricIndices = 1:6;
    end
    for j = metricIndices
        titleText = problem11FigureTitle(titleResult, sprintf("%s (%d runs) | MC: %s", backend, sim.monteCarloRuns, plotReasons(j)));
        fig = figure("Name", titleText, "Visible", visibility, "Units", "pixels", "Position", [100, 100, 840, 690]);
        layout = tiledlayout(fig, 1, 1, "TileSpacing", "compact", "Padding", "loose");
        ax = nexttile(layout);
        histogram(ax, metricRows(:, j), "Normalization", "probability");
        xlabel(ax, metricLabels(j));
        ylabel(ax, "Probability");
        tag = sprintf("problem11_%s_%s_%s_%s", modelName, controllerName, backend, metricNames(j));
        title(ax, plotReasons(j));
        title(layout, titleText, "Interpreter", "none");
        grid(ax, "on");
        metricPath = fullfile(sim.figureDirectory, sprintf("%s.png", tag));
        exportgraphics(fig, metricPath, "Resolution", 400);
        if ~displayFigures
            close(fig);
        end
    end
end

function rows = appendStatistics(rows, metricRows, modelName, controllerName, backend)
    metricNames = ["tracking_iae", "tracking_rmse", "peak_error", "input_effort", "input_violation_count", "max_input_violation"];
    if string(controllerName) == "P10"
        metricNames(end + 1:end + 2) = ["soft_slack_integral", "peak_soft_slack"];
    end
    for metricIndex = 1:numel(metricNames)
        values = sort(metricRows(:, metricIndex));
        p95Index = max(1, ceil(0.95 * numel(values)));
        rows(end + 1, :) = {char(modelName), char(controllerName), char(backend), char(metricNames(metricIndex)), mean(values), median(values), std(values), values(p95Index)};
    end
end
