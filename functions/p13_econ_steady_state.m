function [us, xs] = p13_econ_steady_state(prm, p, z, d)
% P13_ECON_STEADY_STATE  Pump flows us and masses xs that keep the lower-tank
%   levels at z in steady state, for parameters p and disturbances d.
%   From q1 = gamma1 u1 + q3, q2 = gamma2 u2 + q4, q3 = (1-gamma2) u2 + d3,
%   q4 = (1-gamma1) u1 + d4 and q_i = a_i sqrt(2 g h_i).
    a  = p(1:4);  gam = p(5:6);
    q12 = a(1:2).*sqrt(2*prm.g*z);
    Mu  = [gam(1), 1-gam(2); 1-gam(1), gam(2)];
    us  = Mu\(q12 - d);
    xs  = p12_steady_state(p, us, d, prm);
end
