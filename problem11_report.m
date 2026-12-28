%% Report figures and tables for the closed-loop simulations (Chapters 8-11)
% Run problem4_main.m, problem6_noise_tuning.m and main_problem5.m first.
%
% All runs use the closed-loop settings of createSimSettingsCL (Section 11.1).
%   Ch. 8-10   nominal backend: the prediction model is the plant, no noise
%   Ch. 11.2   linear (Ch. 5 model as plant) vs. nonlinear plant, same noise
%   Ch. 11.3   offset-free vs. non-offset-free estimation, nonlinear plant
%              (mean error before the known step's preview, 14-17 min, and at the end, 27-30 min)
%   Ch. 11.4   controller comparison P8/P9/P10, nonlinear plant
%   Ch. 11.5   known vs. unknown reference steps, nonlinear plant
%   Ch. 11.6   Monte Carlo, nonlinear plant
% Figures go to figures/report, LaTeX table rows to figures/report/tables.

root = fileparts(mfilename("fullpath"));
addpath(fullfile(root, "functions"));
addpath(fullfile(root, "Problem6_KF_Demo", "functions"));

if ~exist("RUN_MONTE_CARLO", "var"), RUN_MONTE_CARLO = true; end   % the Monte Carlo part takes about an hour
if ~exist("MONTE_CARLO_RUNS", "var"), MONTE_CARLO_RUNS = []; end    % [] uses sim.monteCarloRuns
% Monte Carlo sets are cached in figures/report/mc/mc_<model>_<controller>.mat.
% MC_ONLY_SET = "P5_P9" computes only that set and stops, so the six sets can
% run as separate MATLAB processes in parallel (e.g. matlab -nojvm -batch ...).
if ~exist("MC_ONLY_SET", "var"), MC_ONLY_SET = ""; end

if ~exist("G_final", "var") || ~exist("markov", "var") || ~exist("Q_id", "var") || ~exist("disc", "var")
    error("problem11_report:missingArtifacts", "Run problem4_main.m, problem6_noise_tuning.m and main_problem5.m first.");
end

p = createParameters();
sim = createSimSettingsCL(p);
outDir = fullfile(root, "figures", "report");
tableDir = fullfile(outDir, "tables");
if ~exist(tableDir, "dir"), mkdir(tableDir); end

artifacts = struct("G_final", {G_final}, "markov", markov, "Q_id", Q_id, "disc", disc);
modelNames = ["P4", "P5"];
controllerNames = ["P8", "P9", "P10"];
simNoOffsetFree = sim;
simNoOffsetFree.offsetFree = false;
for m = modelNames
    models.(m) = buildModel(m, p, sim, artifacts);
    modelsNoOffsetFree.(m) = buildModel(m, p, simNoOffsetFree, artifacts);
    for c = controllerNames
        controllers.(m).(c) = designController(c, models.(m), sim);
        controllersNoOffsetFree.(m).(c) = designController(c, modelsNoOffsetFree.(m), sim);
    end
end

% Fixed colors for the whole report
colors.P4 = [0.0000, 0.4470, 0.7410];
colors.P5 = [0.8500, 0.3250, 0.0980];
colors.P8 = [0.4660, 0.6740, 0.1880];
colors.P9 = [0.0000, 0.4470, 0.7410];
colors.P10 = [0.6350, 0.0780, 0.1840];
colors.linear = [0.3010, 0.7450, 0.9330];
colors.nonlinear = [0.4940, 0.1840, 0.5560];
colors.offsetFree = [0.0000, 0.4470, 0.7410];
colors.noOffsetFree = [0.9290, 0.6940, 0.1250];
modelLabel = struct("P4", "P4 model", "P5", "P5 model");
seed = sim.randomSeed;

mcDir = fullfile(outDir, "mc");
if ~exist(mcDir, "dir"), mkdir(mcDir); end
if strlength(MC_ONLY_SET) > 0
    parts = split(string(MC_ONLY_SET), "_");
    nRuns = sim.monteCarloRuns;
    if ~isempty(MONTE_CARLO_RUNS), nRuns = MONTE_CARLO_RUNS; end
    tStart = tic;
    mcSet = runMonteCarloSet(p, sim, models.(parts(1)), controllers.(parts(1)).(parts(2)), nRuns); %#ok<NASGU>
    save(fullfile(mcDir, "mc_" + MC_ONLY_SET + ".mat"), "mcSet");
    fprintf("Monte Carlo set %s done (%.0f s)\n", MC_ONLY_SET, toc(tStart));
    return;
end

%% Chapters 8-10: nominal simulations, P4 vs. P5
for c = controllerNames
    cases = struct("result", {}, "label", {}, "color", {}, "lineStyle", {});
    for m = modelNames
        r = runClosedLoopSimulation(p, sim, models.(m), controllers.(m).(c), "nominal", seed);
        cases(end + 1) = struct("result", r, "label", modelLabel.(m), "color", colors.(m), "lineStyle", "-"); %#ok<SAGROW>
    end
    plotReportClosedLoop(cases, sim, struct("file", fullfile(outDir, sprintf("ch%02d_nominal_%s", 8 + find(controllerNames == c) - 1, c))));
    fprintf("Nominal %s: P4 max |F - Fs| = %.0f, P5 max slack = %.2f\n", c, max(abs(cases(1).result.inputDeviation(:))), max(cases(2).result.slack(:)));
end

%% 11.2 Linear vs. nonlinear plant (P9)
linNonlinRows = strings(0);
for m = modelNames
    rLin = runClosedLoopSimulation(p, sim, models.(m), controllers.(m).P9, "linear", seed);
    rNon = runClosedLoopSimulation(p, sim, models.(m), controllers.(m).P9, "non-lin", seed);
    cases = struct("result", {rLin, rNon}, "label", {"linear plant", "nonlinear plant"}, ...
        "color", {colors.linear, colors.nonlinear}, "lineStyle", {"-", "-"});
    plotReportClosedLoop(cases, sim, struct("file", fullfile(outDir, sprintf("ch11_linear_vs_nonlinear_%s", m))));
    for r = [rLin, rNon]
        linNonlinRows(end + 1) = sprintf("%s & %s & %.0f & %.0f & %.2f & %.2f \\\\", m, r.backend, r.metrics.iae(1), r.metrics.iae(2), ...
            windowMeanError(r, sim, 1, [27, 30]), windowMeanError(r, sim, 2, [27, 30])); %#ok<SAGROW>
    end
end
writeRows(fullfile(tableDir, "ch11_linear_vs_nonlinear.tex"), linNonlinRows);

%% 11.3 Offset-free vs. non-offset-free estimation (P9, nonlinear plant)
offsetRows = strings(0);
for m = modelNames
    rFree = runClosedLoopSimulation(p, sim, models.(m), controllers.(m).P9, "non-lin", seed);
    rNoFree = runClosedLoopSimulation(p, sim, modelsNoOffsetFree.(m), controllersNoOffsetFree.(m).P9, "non-lin", seed);
    cases = struct("result", {rNoFree, rFree}, "label", {"without integrating states", "offset-free"}, ...
        "color", {colors.noOffsetFree, colors.offsetFree}, "lineStyle", {"-", "-"});
    plotReportClosedLoop(cases, sim, struct("file", fullfile(outDir, sprintf("ch11_offset_free_%s", m)), "showBias", true));
    for pair = {{"without", rNoFree}, {"offset-free", rFree}}
        r = pair{1}{2};
        offsetRows(end + 1) = sprintf("%s & %s & %.2f & %.2f & %.2f & %.2f \\\\", m, pair{1}{1}, ...
            windowMeanError(r, sim, 1, [14, 17]), windowMeanError(r, sim, 2, [14, 17]), ...
            windowMeanError(r, sim, 1, [27, 30]), windowMeanError(r, sim, 2, [27, 30])); %#ok<SAGROW>
    end
end
writeRows(fullfile(tableDir, "ch11_offset_free.tex"), offsetRows);

%% 11.4 Controller comparison (nonlinear plant)
controllerRows = strings(0);
for m = modelNames
    cases = struct("result", {}, "label", {}, "color", {}, "lineStyle", {});
    for c = controllerNames
        r = runClosedLoopSimulation(p, sim, models.(m), controllers.(m).(c), "non-lin", seed);
        cases(end + 1) = struct("result", r, "label", c, "color", colors.(c), "lineStyle", "-"); %#ok<SAGROW>
        controllerRows(end + 1) = sprintf("%s & %s & %.0f & %.0f & %.0f & %s \\\\", m, c, r.metrics.iae(1), r.metrics.iae(2), ...
            r.metrics.maxInputViolation, slackText(r)); %#ok<SAGROW> % applied flow, as in the Monte Carlo table
        if m == "P5" && c == "P10"
            plotReportDisturbanceNoise(r, fullfile(outDir, "ch11_disturbance_noise_P5_P10.png"));
        end
    end
    plotReportClosedLoop(cases, sim, struct("file", fullfile(outDir, sprintf("ch11_controllers_%s", m))));
end
writeRows(fullfile(tableDir, "ch11_controllers.tex"), controllerRows);

%% 11.5 Known vs. unknown reference steps (nonlinear plant)
simKnown = sim; simKnown.announceKnownStep = true; simKnown.announceUnknownStep = true;
simUnknown = sim; simUnknown.announceKnownStep = false; simUnknown.announceUnknownStep = false;
knownRows = strings(0);
bandRows = strings(0);
for m = modelNames
    for c = controllerNames
        rKnown = runClosedLoopSimulation(p, simKnown, models.(m), controllers.(m).(c), "non-lin", seed);
        rUnknown = runClosedLoopSimulation(p, simUnknown, models.(m), controllers.(m).(c), "non-lin", seed);
        knownRows(end + 1) = sprintf("%s & %s & %.0f & %.0f & %.0f & %.0f \\\\", m, c, ...
            rKnown.metrics.iae(1), rUnknown.metrics.iae(1), rKnown.metrics.iae(2), rUnknown.metrics.iae(2)); %#ok<SAGROW>
        if c ~= "P8"
            % realized excursion beyond the +-gamma band, v_i = max(|y_i - r_i| - gamma, 0), integrated over time
            bandRows(end + 1) = sprintf("%s & %s & %.0f & %.0f & %.0f & %.0f \\\\", m, c, ...
                bandViolationIntegral(rKnown, sim, 1), bandViolationIntegral(rUnknown, sim, 1), ...
                bandViolationIntegral(rKnown, sim, 2), bandViolationIntegral(rUnknown, sim, 2)); %#ok<SAGROW>
        end
        if m == "P5" && c == "P9"
            cases = struct("result", {rKnown, rUnknown}, "label", {"steps known", "steps unknown"}, ...
                "color", {colors.P9, colors.linear}, "lineStyle", {"-", "--"});
            plotReportClosedLoop(cases, sim, struct("file", fullfile(outDir, "ch11_known_vs_unknown_P5_P9")));
        end
    end
end
writeRows(fullfile(tableDir, "ch11_known_vs_unknown.tex"), knownRows);
writeRows(fullfile(tableDir, "ch11_band_violations.tex"), bandRows);

%% 11.6 Monte Carlo (nonlinear plant)
if RUN_MONTE_CARLO
    nRuns = sim.monteCarloRuns;
    if ~isempty(MONTE_CARLO_RUNS), nRuns = MONTE_CARLO_RUNS; end
    mc = struct();
    mcRows = strings(0);
    for m = modelNames
        for c = controllerNames
            tStart = tic;
            cacheFile = fullfile(mcDir, "mc_" + m + "_" + c + ".mat");
            if isfile(cacheFile)
                loaded = load(cacheFile, "mcSet");
                mc.(m).(c) = loaded.mcSet;
            else
                mc.(m).(c) = runMonteCarloSet(p, sim, models.(m), controllers.(m).(c), nRuns);
            end
            s = mc.(m).(c);
            fprintf("Monte Carlo %s/%s: %d runs, %d failed, %.0f s\n", m, c, nRuns, s.failed, toc(tStart));
            mcRows(end + 1) = sprintf("%s & %s & %.0f $\\pm$ %.0f & %.0f $\\pm$ %.0f & %.0f & %s \\\\", m, c, ...
                mean(s.iae(:, 1), "omitnan"), std(s.iae(:, 1), "omitnan"), mean(s.iae(:, 2), "omitnan"), std(s.iae(:, 2), "omitnan"), ...
                max(s.maxViolation), mcSlackText(s, c)); %#ok<SAGROW>
        end
    end
    writeRows(fullfile(tableDir, "ch11_monte_carlo.tex"), mcRows);
    save(fullfile(outDir, "monte_carlo_results.mat"), "mc", "-v7.3");

    for m = modelNames
        sets = struct("label", {}, "color", {}, "t", {}, "reference", {}, "levels", {}, "pumps", {}, "slack", {});
        for c = controllerNames
            s = mc.(m).(c);
            slack = [];
            if c == "P10", slack = s.slack; end
            sets(end + 1) = struct("label", c, "color", colors.(c), "t", s.t, "reference", s.reference, ...
                "levels", s.levels, "pumps", s.pumps, "slack", slack); %#ok<SAGROW>
        end
        plotReportMonteCarlo(sets, sim, struct("file", fullfile(outDir, sprintf("ch11_monte_carlo_%s", m))));
        % level and pump-flow distributions over the runs one minute after each step
        plotReportMonteCarloDistributions(sets, sim, struct("file", fullfile(outDir, sprintf("ch11_monte_carlo_distributions_%s.png", m))));
    end
end

fprintf("Report figures written to %s\n", outDir);

%% Local functions
function controller = designController(name, model, sim)
    controller.name = name;
    if name == "P10"
        controller.mpc = mpc_design_soft(model.A, model.B, model.C, model.G, sim.Np, sim.Q, sim.S, sim.Weta, sim.gamma);
    else
        controller.mpc = mpc_design(model.A, model.B, model.C, model.G, sim.Np, sim.Q, sim.S);
    end
end

function e = windowMeanError(result, sim, tank, windowMinutes)
    % Mean tracking error y - r over a time window [min]: the remaining offset,
    % since the noise averages out.
    mask = result.t >= windowMinutes(1) * 60 & result.t < windowMinutes(2) * 60;
    y = result.output(tank, :);
    if isfield(result, "outputMode") && result.outputMode == "deviation"
        y = y + result.outputOffset(tank);
    end
    e = mean(y(mask) - result.reference(tank, mask));
end

function v = bandViolationIntegral(result, sim, tank)
    % Time integral of the realized excursion beyond the +-gamma band [cm s]
    y = result.output(tank, :);
    if isfield(result, "outputMode") && result.outputMode == "deviation"
        y = y + result.outputOffset(tank);
    end
    excursion = max(abs(y - result.reference(tank, :)) - sim.gamma, 0);
    v = sum(excursion) * sim.Ts;
end

function v = maxViolationOfPhysicalLimits(result, sim)
    % Largest requested flow outside the P9/P10 limits [cm^3/s]
    requested = result.inputDeviation + [sim.F1; sim.F2];
    v = max([sim.inputMin - requested; requested - sim.inputMax; zeros(1, size(requested, 2))], [], "all");
end

function txt = slackText(result)
    if strcmp(result.controller, "P10")
        txt = sprintf("%.0f", result.metrics.totalSlackIntegral);
    else
        txt = "--";
    end
end

function txt = mcSlackText(s, controllerName)
    if controllerName == "P10"
        txt = sprintf("%.0f $\\pm$ %.0f", mean(s.slackIntegral, "omitnan"), std(s.slackIntegral, "omitnan"));
    else
        txt = "--";
    end
end

function s = runMonteCarloSet(p, sim, model, controller, nRuns)
    % Runs with seeds sim.randomSeed + (0:nRuns-1); initial levels, initial
    % disturbances, disturbance noise and measurement noise all vary.
    nT = numel(sim.t);
    levels = nan(nRuns, nT, 2);
    pumps = nan(nRuns, nT - 1, 2);
    slack = nan(nRuns, nT - 1, 2);
    iae = nan(nRuns, 2);
    maxViolation = nan(nRuns, 1);
    slackIntegral = nan(nRuns, 1);
    failed = false(nRuns, 1);
    parfor trial = 1:nRuns
        try
            r = runClosedLoopSimulation(p, sim, model, controller, "non-lin", sim.randomSeed + trial - 1);
            levels(trial, :, :) = reshape(r.output.', 1, nT, 2);
            pumps(trial, :, :) = reshape(r.pumpFlow.', 1, nT - 1, 2);
            slack(trial, :, :) = reshape(r.slack.', 1, nT - 1, 2);
            iae(trial, :) = r.metrics.iae.';
            maxViolation(trial) = r.metrics.maxInputViolation;
            slackIntegral(trial) = r.metrics.totalSlackIntegral;
        catch
            failed(trial) = true;
        end
    end
    ok = ~failed;
    referenceRun = runClosedLoopSimulation(p, sim, model, controller, "nominal", sim.randomSeed);
    reference = referenceRun.reference;
    s = struct("t", sim.t, "reference", reference, "levels", levels(ok, :, :), "pumps", pumps(ok, :, :), ...
        "slack", slack(ok, :, :), "iae", iae(ok, :), "maxViolation", maxViolation(ok), ...
        "slackIntegral", slackIntegral(ok), "failed", nnz(failed));
end

function writeRows(file, rows)
    fid = fopen(file, "w");
    fprintf(fid, "%s\n", rows);
    fclose(fid);
end
