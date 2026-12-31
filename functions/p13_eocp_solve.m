function [uk, ocp, info] = p13_eocp_solve(ocp, xk, dk, ck, ukm1, zlbk)
% P13_EOCP_SOLVE  Solve the economic OCP at t_k (receding horizon) and
%   return the first input. ck is the price forecast over the horizon and
%   zlbk (optional, 2 x N) the minimum level plus back-off over the horizon.
%   The previous solution, shifted one sample, is the initial guess and the
%   fallback if IPOPT does not converge.
    opti = ocp.opti;
    opti.set_value(ocp.x0, xk);
    opti.set_value(ocp.d, dk);
    opti.set_value(ocp.c, ck);
    opti.set_value(ocp.ukm1, ukm1);
    if nargin >= 6, opti.set_value(ocp.zlb, zlbk); end
    if isempty(ocp.Xguess)
        ocp.Xguess = repmat(xk, 1, ocp.N+1);
        ocp.Uguess = repmat(ukm1, 1, ocp.N);
        ocp.Eguess = zeros(2, ocp.N);
    end
    opti.set_initial(ocp.X, ocp.Xguess);
    opti.set_initial(ocp.U, ocp.Uguess);
    opti.set_initial(ocp.E, ocp.Eguess);

    Uprev = ocp.Uguess;  Xprev = ocp.Xguess;  Eprev = ocp.Eguess;
    tic;
    try
        sol = opti.solve();
        Xs = sol.value(ocp.X);  Us = sol.value(ocp.U);  Es = sol.value(ocp.E);
        st = sol.stats();  info.ok = true;
        info.costPred = sol.value(ocp.phiE);
    catch
        % Not converged: apply the previous optimal plan, shifted one sample
        Xs = Xprev;  Us = Uprev;  Es = Eprev;
        st = opti.debug.stats();  info.ok = false;
        info.costPred = NaN;
    end
    info.time = toc;
    info.iter = st.iter_count;
    info.status = st.return_status;

    Us = min(max(Us, repmat(ocp.umin, 1, ocp.N)), repmat(ocp.umax, 1, ocp.N));
    uk = Us(:, 1);
    ocp.Xguess = [Xs(:, 2:end), Xs(:, end)];
    ocp.Uguess = [Us(:, 2:end), Us(:, end)];
    ocp.Eguess = max([Es(:, 2:end), Es(:, end)], 0);
    info.Upred = Us;  info.Xpred = Xs;  info.Epred = Es;
end
