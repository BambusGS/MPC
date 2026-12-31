function [m, F] = p12_plant_step(prm, m, F, u, Fmean, dW)
% P12_PLANT_STEP  True plant over one sample interval (zero-order hold on u):
%   dm = f(m, u, F; theta_true) dt
%   dF = aF (Fmean - F) dt + sigF dw      (Euler-Maruyama, step prm.dt)
%   dW: 2 x nSub Wiener increments.
    dt = prm.dt;
    for j = 1:size(dW, 2)
        fm = p12_drift(m, u, F, prm.theta, prm);
        F  = F + prm.aF.*(Fmean - F)*dt + prm.sigF.*dW(:, j);
        m  = max(m + fm*dt, 0);
        F  = max(F, 0);
    end
end
