function mt = p13_metrics(res, prm, eco)
% P13_METRICS  Economic and constraint performance of a closed-loop run.
    Ts  = prm.Ts;
    Ns  = size(res.u, 2);
    c   = res.c(1:Ns);
    vol = Ts/1000*sum(res.u, 1);                       % litres pumped per sample
    mt.cost   = sum(c.*vol);                           % [cost units]
    mt.water  = sum(vol);                              % [L]
    mt.price  = mt.cost/mt.water;                      % average price paid [cost/L]
    viol      = max(eco.zmin - res.h(1:2, :), 0);      % violation of the minimum level [cm]
    mt.iav    = sum(viol, 2)*Ts;                       % integrated violation [cm s]
    mt.maxViol = max(viol, [], 2);                     % [cm]
    mt.fracBelow = mean(viol > 0, 2)*100;              % [% of samples]
    mt.rom    = sum(diff([res.u(:, 1), res.u], 1, 2).^2, 2);
    mt.cpuMean = mean(res.cpu);  mt.cpuMax = max(res.cpu);
    mt.iterMean = mean(res.iter);
    mt.nFail  = sum(~res.ok);
end
