function scen = p12_scenario_problem11(prm, simCL)
% P12_SCENARIO_PROBLEM11  Closed-loop scenario of Problem 11 (createSimSettingsCL):
%   reference steps (unannounced and announced), simulation time and random
%   initial levels and disturbances, for the controllers of Problems 12-13.
    scen.name = 'A';
    scen.tf   = simCL.tf - simCL.t0;
    scen.z0   = simCL.reference(:);
    r = scen.z0;
    scen.steps = struct('t',     {simCL.unknownStepTime, simCL.knownStepTime}, ...
                        'out',   {simCL.unknownStepOutput, simCL.knownStepOutput}, ...
                        'value', {r(simCL.unknownStepOutput)*(1 + simCL.unknownStepFraction), ...
                                  r(simCL.knownStepOutput)*(1 + simCL.knownStepFraction)}, ...
                        'known', {simCL.announceUnknownStep, simCL.announceKnownStep});
    scen.Fsteps = struct('t', {}, 'idx', {}, 'value', {});
    rng(simCL.randomSeed);
    scen.h0 = prm.hs.*(1 + simCL.initialHeightStdFraction*randn(4, 1));
    scen.F0 = simCL.initialDisturbance(:) + simCL.initialDisturbanceStd(:).*randn(2, 1);
end
