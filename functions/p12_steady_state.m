function xs = p12_steady_state(p, u, d, prm)
% P12_STEADY_STATE  Steady-state tank masses for parameters p, inputs u and
%   disturbances d. Valid for numeric and CasADi arguments.
    a  = p(1:4);  gam = p(5:6);
    q3 = (1-gam(2))*u(2) + d(1);
    q4 = (1-gam(1))*u(1) + d(2);
    q  = [gam(1)*u(1) + q3; gam(2)*u(2) + q4; q3; q4];
    xs = prm.rho*prm.A.*(q.^2./(2*prm.g*a.^2));
end
