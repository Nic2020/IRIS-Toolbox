%% Kalman filter results should not depend on the order in which equations are written
%
% Two copies of one small linear model that differ only in where the equation for z is
% written: before or after the equations for u1..u4. Same equations, same parameters, same
% data, so the likelihood and the smoothed shocks are mathematically identical. The model has
% a slow exogenous process z with a very small shock (SD 1e-6) that is observed exactly, and
% four ordinary exogenous processes u1..u4 that move the same forward-looking variables.
%
% With Triangular=false the two copies agree to about 1e-9 (the original-coordinate matrices
% are themselves computed from the triangular solution, so they carry some rounding of their
% own); with the default they do not.
%
% Run from the toolbox root: run("examples/demo_equation_order.m"). Takes a few seconds.

tmp = tempname();  mkdir(tmp);
equations = [
    "!transition-shocks"
    "    e_x, e_z, e_u1, e_u2, e_u3, e_u4"
    "!measurement-variables"
    "    y1, y2"
    "!measurement-shocks"
    "    w"
    "!transition-equations"
    "    x = 0.75*x{-1} + z{-1} + 0.5*u1{-1} + 0.25*u2{-1} + 0.1667*u3{-1} + 0.125*u4{-1} + e_x;"
    "    z = 0.4*z{-1} + e_z;"
    "    u1 = 0.9*u1{-1} + e_u1;"
    "    u2 = 0.9*u2{-1} + e_u2;"
    "    u3 = 0.9*u3{-1} + e_u3;"
    "    u4 = 0.9*u4{-1} + e_u4;"
    "    l = x{-1};"
    "    d = x + l;"
    "    f = 0.875*f{+1} + x + z + 1.25*u1 + 1.5*u2 + 1.75*u3 + 2*u4 + 0.25*l{-1} + 0.125*d{-1};"
    "    g = 0.75*g{+1} + x - z + 0.125*u1 - 0.25*u2 - 0.625*u3 - u4 + 0.125*d{-1};"
    "!measurement-equations"
    "    y1 = x + w;"
    "    y2 = z;"
];
zEquation = "    z = 0.4*z{-1} + e_z;";
others = equations(~strcmp(equations, zEquation));
at = find(strcmp(others, "    u4 = 0.9*u4{-1} + e_u4;"));
orders = {equations, [others(1:at); zEquation; others(at+1:end)]};   % z equation before / after u1..u4
for k = 1:2
    file = fullfile(tmp, "model" + k + ".model");
    writelines(["!transition-variables"; "    x, z, u1, u2, u3, u4, l, d, f, g"; orders{k}], file);
    mk = Model.fromFile(file, Linear=true);
    mk = assign(mk, "std_e_x", 1, "std_e_z", 1e-6, "std_e_u1", 1, "std_e_u2", 1, ...
        "std_e_u3", 1, "std_e_u4", 1, "std_w", 0.01);
    mk = solve(mk);
    models{k} = steady(mk); %#ok<SAGROW>
end

% One data set, simulated from the first copy
range = qq(2001, 1):qq(2016, 4);
rng(1);
d = zerodb(models{1}, range);
for e = ["e_x", "e_z", "e_u1", "e_u2", "e_u3", "e_u4", "w"]
    d.(e)(range) = models{1}.("std_" + e) * randn(numel(range), 1);
end
s = simulate(models{1}, d, range, Anticipate=false);
obs = struct("y1", s.y1, "y2", s.y2);

% Filter both copies with both settings of the option
shocks = ["e_x", "e_z", "e_u1", "e_u2", "e_u3", "e_u4"];
sd = [1, 1e-6, 1, 1, 1, 1];
for triangular = [true, false]
    for k = 1:2
        [out, ~, info] = kalmanFilter(models{k}, obs, range, Relative=false, Triangular=triangular);
        mll(k) = info.MinusLogLik; %#ok<SAGROW>
        u{k} = cell2mat(arrayfun(@(n) double(out.Mean.(n)(range)), shocks, UniformOutput=false)) ./ sd; %#ok<SAGROW>
    end
    dMll(triangular+1) = abs(mll(1) - mll(2)); %#ok<SAGROW>
    dShocks(triangular+1) = max(abs(u{1} - u{2}), [], "all"); %#ok<SAGROW>
    fprintf("Triangular=%-5s  -logL %.10f vs %.10f (difference %.2g); smoothed shocks differ by " + ...
        "up to %.2g standard deviations\n", string(triangular), mll(1), mll(2), dMll(triangular+1), ...
        dShocks(triangular+1));
end

assert(dMll(1) < 1e-7 && dShocks(1) < 1e-7, ...
    "With Triangular=false the two equation orders should give the same results.");
