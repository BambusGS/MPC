function [uk, ocp, info] = p12_ocp_solve(ocp, xk, dk, zbar, ukm1)
% P12_OCP_SOLVE  Solve the OCP at t_k and return the first input (receding
%   horizon). The previous solution, shifted one sample, is the initial guess.
    opti = ocp.opti;
    opti.set_value(ocp.x0, xk);
    opti.set_value(ocp.d, dk);
    opti.set_value(ocp.zbar, zbar);
    opti.set_value(ocp.ukm1, ukm1);
    if isempty(ocp.Xguess)
        ocp.Xguess = repmat(xk, 1, ocp.N+1);
        ocp.Uguess = repmat(ukm1, 1, ocp.N);
    end
    opti.set_initial(ocp.X, ocp.Xguess);
    opti.set_initial(ocp.U, ocp.Uguess);

    tic;
    try
        sol  = opti.solve();
        Xs   = sol.value(ocp.X);  Us = sol.value(ocp.U);
        st   = sol.stats();
        info.ok = true;
        info.status = st.return_status;
    catch
        Xs   = opti.debug.value(ocp.X);  Us = opti.debug.value(ocp.U);
        st   = opti.debug.stats();
        info.ok = false;
        info.status = st.return_status;
    end
    info.time = toc;
    info.iter = st.iter_count;

    Us = min(max(Us, repmat(ocp.umin, 1, ocp.N)), repmat(ocp.umax, 1, ocp.N));
    uk = Us(:, 1);
    ocp.Xguess = [Xs(:, 2:end), Xs(:, end)];
    ocp.Uguess = [Us(:, 2:end), Us(:, end)];
    info.Upred = Us;  info.Xpred = Xs;
end
