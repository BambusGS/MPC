function p12_check_casadi()
% P12_CHECK_CASADI  Stop with a clear message if CasADi is not on the path.
    try
        casadi.MX.sym('test');
    catch
        error('P12:casadi', ['CasADi was not found (needed for Problems 12 and 13). Download ', ...
              'casadi-3.8.2-windows64-matlab2018b.zip from https://github.com/casadi/casadi/releases, ', ...
              'unzip it and set casadiPath at the top of main.m to that folder.']);
    end
end
