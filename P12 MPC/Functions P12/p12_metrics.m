function mt = p12_metrics(res, prm, ocp)
% P12_METRICS  Closed-loop performance (same definitions as Problem 11,
%   computeProblem11Metrics) plus the rate of movement of the inputs.
    Ts = prm.Ts;
    e  = res.h(1:2, :) - res.zref;
    dU = diff([prm.us, res.u], 1, 2);
    mt.iae    = sum(abs(e), 2)*Ts;                  % [cm s]
    mt.rmse   = sqrt(mean(e.^2, 2));                % [cm]
    mt.peak   = max(abs(e), [], 2);                 % [cm]
    mt.effort = sum((res.u - prm.us).^2, 2)*Ts;     % [(cm^3/s)^2 s]
    mt.rom    = sum(dU.^2, 2);                      % sum ||du||^2 [(cm^3/s)^2]
    mt.nBound = sum(any(res.u <= ocp.umin + 1e-3 | res.u >= ocp.umax - 1e-3, 1));
    mt.cpuMean = mean(res.cpu);
    mt.cpuMax  = max(res.cpu);
    mt.iterMean = mean(res.iter);
    mt.nFail  = sum(~res.ok);
end
