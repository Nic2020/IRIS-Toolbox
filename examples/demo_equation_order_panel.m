%% The table of the PR: equation-order differences over shock sizes, data sets and Relative
% Same model as demo_equation_order.m. For each SD of the small shock, seed and Relative
% setting, the -logL and smoothed-shock differences between the two equation orders, with the
% default and with Triangular=false. Run from the toolbox root:
% run("examples/demo_equation_order_panel.m")

fprintf("%6s %4s %5s | %-26s | %-26s\n", "SD", "seed", "rel", "default: -logL, shocks", "option: -logL, shocks");
for sdz = [1e-6, 1e-4, 1e-2]
    for seed = 1:5
        for relative = [false, true]
            [dl, ds] = i_run(sdz, seed, relative);
            fprintf("%6.0e %4d %5d | %10.2g %10.2g SD | %10.2g %10.2g SD\n", sdz, seed, relative, ...
                dl(2), ds(2), dl(1), ds(1));
        end
    end
end


function [dMll, dShocks] = i_run(sdz, seed, relative)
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
        mk = assign(mk, "std_e_x", 1, "std_e_z", sdz, "std_e_u1", 1, "std_e_u2", 1, ...
            "std_e_u3", 1, "std_e_u4", 1, "std_w", 0.01);
        mk = solve(mk);
        models{k} = steady(mk); %#ok<SAGROW>
    end

    % One data set, simulated from the first copy
    range = qq(2001, 1):qq(2016, 4);
    rng(seed);
    d = zerodb(models{1}, range);
    for e = ["e_x", "e_z", "e_u1", "e_u2", "e_u3", "e_u4", "w"]
        d.(e)(range) = models{1}.("std_" + e) * randn(numel(range), 1);
    end
    s = simulate(models{1}, d, range, Anticipate=false);
    obs = struct("y1", s.y1, "y2", s.y2);

    shocks = ["e_x", "e_z", "e_u1", "e_u2", "e_u3", "e_u4"];
    sd = [1, sdz, 1, 1, 1, 1];
    for triangular = [true, false]
        for k = 1:2
            [out, ~, info] = kalmanFilter(models{k}, obs, range, Relative=relative, Triangular=triangular);
            mll(k) = info.MinusLogLik; %#ok<AGROW>
            u{k} = cell2mat(arrayfun(@(n) double(out.Mean.(n)(range)), shocks, UniformOutput=false)) ./ sd; %#ok<AGROW>
        end
        dMll(triangular+1) = abs(mll(1) - mll(2)); %#ok<AGROW>
        dShocks(triangular+1) = max(abs(u{1} - u{2}), [], "all"); %#ok<AGROW>
    end
end
