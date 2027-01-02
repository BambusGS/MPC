function op = computeSteadyState(u, d, p)
    % Steady state of the four-tank system for constant pump and disturbance flows
    %
    % The steady state x_s solves f(x_s, u, d, p) = 0. As in Problem 4, it is
    % computed numerically with fsolve.
    %
    % Inputs:
    %   u: Pump flow rates [F1; F2] [cm^3/s]
    %   d: Disturbance flow rates [F3; F4] [cm^3/s]
    %   p: Parameter structure created by createParameters()
    %
    % Output:
    %   op: Structure with the fields
    %       x: Tank masses (state) [g]
    %       y: Measured heights, tanks 1 and 2 [cm]
    %       z: Controlled heights, tanks 1 and 2 [cm]
    %       h: Heights of all four tanks [cm]
    %       q: Outflows of all four tanks [cm^3/s]
    %       u, d: The inputs the steady state belongs to

    a = p.a;         % Pipe areas [cm^2]
    A = p.A;         % Tank areas [cm^2]
    g = p.g;         % Gravity [cm/s^2]
    rho = p.rho;     % Water density [g/cm^3]

    % Solve dx/dt = f(x, u, d, p) = 0 for the tank masses [g]
    x_guess = 5000 * ones(4, 1); % Initial guess, as in Problem 4
    options = optimoptions('fsolve', 'Display', 'off', ...
        'FunctionTolerance', 1e-12, 'StepTolerance', 1e-12);
    [x, ~, exitflag] = fsolve(@(x) quadrupleTankProcess(0, x, u, d, p), ...
        x_guess, options);
    if exitflag <= 0
        error('computeSteadyState:fsolve', 'fsolve did not find a steady state.');
    end

    % Levels and outflows (Torricelli's law) at the steady state
    h = x ./ (rho .* A);         % Heights [cm]
    q = a .* sqrt(2 * g * h);    % Outflows [cm^3/s]

    op.x = x;
    op.y = systemSense(x, p);
    op.z = systemOutput(x, p);
    op.h = h;
    op.q = q;
    op.u = u;
    op.d = d;
end
