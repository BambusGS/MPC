function f = p12_drift(x, u, d, p, prm)
% P12_DRIFT  Mass balances of the modified four-tank system,
%   dm/dt = rho*(q_in - q_out),  q_out,i = a_i*sqrt(2 g h_i),  h_i = m_i/(rho A_i).
%   x = m (4x1) [g], u = [F1;F2], d = [F3;F4] [cm^3/s], p = [a; gamma].
%   Valid for numeric and CasADi arguments.
    a    = p(1:4);  gam = p(5:6);
    h    = x(1:4)./(prm.rho*prm.A);
    qout = a.*sqrt(2*prm.g*max(h, 1e-6));
    qin  = [gam(1)*u(1) + qout(3);
            gam(2)*u(2) + qout(4);
            (1-gam(2))*u(2) + d(1);
            (1-gam(1))*u(1) + d(2)];
    f = prm.rho*(qin - qout);
end
