function tests = test_kalman_triangular
% Tests of the Triangular option of kalmanFilter on a small synthetic model.
%
% With Triangular=false the Kalman filter runs in the model's own state variables instead of
% the triangular coordinates of the solution. Each test compares the option with an exact
% reference or with the default (Triangular=true) on a well-conditioned model, where both
% must agree.
%
% Run from the toolbox root: buildtool test (or runtests("tests") with the toolbox started).

tests = functiontests(localfunctions);

end%


function setupOnce(testCase)
    folder = tempname();
    mkdir(folder);
    testCase.addTeardown(@rmdir, folder, "s");
    text = [
        "!transition-variables"
        "    x1, x2, x3, p, q, s, z"
        "!transition-shocks"
        "    e1, e2, e3"
        "!measurement-variables"
        "    y1, y2, y3"
        "!measurement-shocks"
        "    m1, m2, m3"
        "!parameters"
        "    rho1"
        "!transition-equations"
        "    x1 = rho1*x1{-1} - 0.4*x2{-1} + e1;"
        "    x2 = 0.5*x1{-1} + 0.7*x2{-1} + e2;"
        "    x3 = 0.6*x3{-1} + 0.5*x1{-1} + e3;"
        "    p = 0.95*p{+1} + 0.1*x1 + 0.1*x3;"
        "    q = 0.5*q{-1} + 0.3*p;"
        "    s = x1 - x3 + 0.5*q;"
        "    z = s{-1};"
        "!measurement-equations"
        "    y1 = x1 + m1;"
        "    y2 = s + p + m2;"
        "    y3 = z + q + m3;"
    ];
    range = qq(2000, 1):qq(2024, 4);
    m = local_build(text, fullfile(folder, "check.model"));
    testCase.TestData.folder = folder;
    testCase.TestData.text = text;
    testCase.TestData.range = range;
    testCase.TestData.m = m;
    testCase.TestData.obs = local_data(m, range);
    testCase.TestData.args = {"OutputData", ["predict", "filter", "smooth"], "MeanOnly", false, ...
        "ReturnStd", true, "ReturnMse", true, "ReturnMedian", true, "FlatOutput", false, ...
        "Relative", false};
end%


function testAgainstExactReference(testCase)
    % Initial MSE against a direct solve; -logL and smoothed shocks against the stacked QR
    % least-squares smoother in tests/private/reference_smoother.m
    [m, obs, range, args] = local_unpack(testCase);
    shockNames = reshape(string(get(m, "eList")), [], 1);
    S = arrayfun(@(n) m.("std_" + n), shockNames);
    ref = reference_smoother(m, obs, range, ones(numel(S), 1), prior_factor="sqrt");
    [out, ~, info] = kalmanFilter(m, obs, range, args{:}, "Triangular", false);

    [T, R, ~, ~, ~, ~, ~, Omg] = sspace(m, Triangular=false);
    nb = size(T, 2);
    nf = size(T, 1) - nb;
    ne = numel(S);
    Tb = T(nf+1:end, :);
    Rb = R(nf+1:end, 1:ne);
    Sb = Rb*Omg(1:ne, 1:ne)*Rb';
    P0 = reshape((eye(nb^2) - kron(Tb, Tb)) \ Sb(:), nb, nb);   % direct solve of P = Tb*P*Tb' + Sb
    shocks = cell2mat(arrayfun(@(n) reshape(double(out.Smooth.Mean.(n)(range)), 1, []), ...
        shockNames, UniformOutput=false));

    verifyLessThanOrEqual(testCase, norm(info.Initials{2} - P0, 1)/norm(P0, 1), 1e-12, ...
        "Initial MSE against the direct solve");
    verifyLessThanOrEqual(testCase, abs(info.MinusLogLik - ref.minus_loglik), 1e-9, ...
        "-logL against the QR reference");
    verifyLessThanOrEqual(testCase, max(abs(shocks - ref.shocks) ./ S, [], "all"), 1e-10, ...
        "Smoothed shocks against the QR reference, in standard deviations");
end%


function testAllOutputsAgainstDefault(testCase)
    [m, obs, range, args] = local_unpack(testCase);
    out0 = kalmanFilter(m, obs, range, args{:}, "Triangular", false);
    out1 = kalmanFilter(m, obs, range, args{:});
    verifyLessThanOrEqual(testCase, local_maxdiff(testCase, out0, out1), 1e-9, ...
        "Every output, option against default (relative difference)");
end%


function testRelativeTrue(testCase)
    % Relative=true is the default of kalmanFilter: -logL and the estimated variance scale
    [m, obs, range] = local_unpack(testCase);
    [~, ~, r0] = kalmanFilter(m, obs, range, "Triangular", false);
    [~, ~, r1] = kalmanFilter(m, obs, range);
    verifyLessThanOrEqual(testCase, abs(r0.MinusLogLik - r1.MinusLogLik), 1e-9, "-logL");
    verifyLessThanOrEqual(testCase, abs(r0.VarScale - r1.VarScale)/abs(r1.VarScale), 1e-9, "VarScale");
end%


function testLoglikAndEstimateAgree(testCase)
    % kalmanFilter, loglik and the objective of estimate pass the option through
    [m, obs, range] = local_unpack(testCase);
    E = struct("rho1", {{0.8, 0, 0.99}});
    for rho = [0.5, 0.65, 0.8, 0.9]
        mr = m;
        mr.rho1 = rho;
        mr = solve(mr);
        [~, ~, k0] = kalmanFilter(mr, obs, range, "Relative", false, "Triangular", false);
        l0 = loglik(mr, obs, range, "Relative", false, "Triangular", false);
        E.rho1{1} = rho;
        [~, pos] = estimate(mr, obs, range, E, [], ...
            "Filter", {"Relative", false, "Triangular", false}, ...
            "Solver", @(f, x0, lb, ub, opt) x0, "Summary", "struct", "NoSolution", Inf);
        verifyLessThanOrEqual(testCase, abs(l0 - k0.MinusLogLik), 1e-9, ...
            sprintf("loglik against kalmanFilter, rho1=%g", rho));
        verifyLessThanOrEqual(testCase, abs(-pos.InitLogPost - k0.MinusLogLik), 1e-9, ...
            sprintf("estimate objective against kalmanFilter, rho1=%g", rho));
    end
end%


function testParameterVariants(testCase)
    % Two parameter variants in one call give the same as one call each
    [m, obs, range, args] = local_unpack(testCase);
    mv = alter(m, 2);
    mv.rho1 = [0.8, 0.6];
    mv = solve(mv);
    [outV, ~, infoV] = kalmanFilter(mv, obs, range, args{:}, "Triangular", false);
    for v = 1:2
        [outS, ~, infoS] = kalmanFilter(mv(v), obs, range, args{:}, "Triangular", false);
        verifyLessThanOrEqual(testCase, abs(infoV.MinusLogLik(v) - infoS.MinusLogLik), 1e-12, ...
            sprintf("-logL, variant %d", v));
        verifyLessThanOrEqual(testCase, max(abs(double(outV.Smooth.Mean.x1(range, v)) ...
            - double(outS.Smooth.Mean.x1(range)))), 1e-12, sprintf("Smoothed x1, variant %d", v));
    end
end%


function testMissingObservationsAndAhead(testCase)
    [m, obs, range, args] = local_unpack(testCase);
    obs.y1(range(2:2:end)) = NaN;                                   % one series, alternating dates
    for y = ["y1", "y2", "y3"]
        obs.(y)(range(40)) = NaN;                                   % no observation at one date
        obs.(y)(range(end-1:end)) = NaN;                            % last two dates
    end
    [out0, ~, info0] = kalmanFilter(m, obs, range, args{:}, "Ahead", 3, "Triangular", false);
    [out1, ~, info1] = kalmanFilter(m, obs, range, args{:}, "Ahead", 3);
    verifyLessThanOrEqual(testCase, local_maxdiff(testCase, out0, out1), 1e-9, "Every output");
    verifyLessThanOrEqual(testCase, abs(info0.MinusLogLik - info1.MinusLogLik), 1e-9, "-logL");
end%


function testUnitRootRejected(testCase)
    % The option is for stationary models: a unit root stops with a clear message,
    % while the default still runs
    [~, obs, range] = local_unpack(testCase);
    text = replace(testCase.TestData.text, "x3 = 0.6*x3{-1}", "x3 = x3{-1}");
    mu = local_build(text, fullfile(testCase.TestData.folder, "unit_root.model"));
    kalmanFilter(mu, obs, range, "Relative", false);
    message = "";
    try
        kalmanFilter(mu, obs, range, "Relative", false, "Triangular", false);
    catch err
        message = string(err.message);
    end
    verifySubstring(testCase, message, "stationary");
end%


function testShockMeanOverrides(testCase)
    % Shock means overridden in future periods, anticipated and unanticipated
    [m, obs, range, args] = local_unpack(testCase);
    override = struct();
    override.e1 = Series(range, zeros(numel(range), 1));
    override.e1(range(10)) = 0.5;
    override.e1(range(60)) = -1;
    override.e3 = Series(range, zeros(numel(range), 1));
    override.e3(range(30)) = 0.8;
    for anticipate = [true, false]
        [out0, ~, info0] = kalmanFilter(m, obs, range, args{:}, "Override", override, ...
            "Anticipate", anticipate, "Triangular", false);
        [out1, ~, info1] = kalmanFilter(m, obs, range, args{:}, "Override", override, ...
            "Anticipate", anticipate);
        label = sprintf(" (Anticipate=%d)", anticipate);
        verifyLessThanOrEqual(testCase, local_maxdiff(testCase, out0, out1), 1e-9, "Every output" + label);
        verifyLessThanOrEqual(testCase, abs(info0.MinusLogLik - info1.MinusLogLik), 1e-9, "-logL" + label);
    end
    [~, ~, infoNone] = kalmanFilter(m, obs, range, args{:});
    verifyGreaterThan(testCase, abs(info1.MinusLogLik - infoNone.MinusLogLik), 1e-3, ...
        "The override should change -logL");
end%


function testEquationOrderExample(testCase) %#ok<INUSD>
    % The example asserts that, with Triangular=false, two copies of one model written in a
    % different equation order give the same results
    run(fullfile(iris.root(), "examples", "demo_equation_order.m"));
end%


%
% Local functions
%


function [m, obs, range, args] = local_unpack(testCase)
    m = testCase.TestData.m;
    obs = testCase.TestData.obs;
    range = testCase.TestData.range;
    args = testCase.TestData.args;
end%


function worst = local_maxdiff(testCase, a, b)
    % Largest relative difference between two Kalman outputs, field by field
    [n1, v1] = flatten_output(a, "");
    [n2, v2] = flatten_output(b, "");
    assertEqual(testCase, n1, n2, "The two outputs have different fields");
    worst = 0;
    for i = 1:numel(n1)
        x = v1{i};
        y = v2{i};
        assertEqual(testCase, isnan(x), isnan(y), "Different missing values in " + n1(i));
        k = ~isnan(x);
        worst = max([worst; abs(x(k) - y(k)) ./ max(1, abs(y(k)))]);
    end
end%


function obs = local_data(m, range)
    rng(2);
    d = zerodb(m, range);
    for e = reshape(string(get(m, "eList")), 1, [])
        d.(e)(range) = m.("std_" + e) * randn(numel(range), 1);
    end
    s = simulate(m, d, range, Anticipate=false);
    obs = struct();
    for y = reshape(string(get(m, "yList")), 1, [])
        obs.(y) = s.(y);
    end
end%


function m = local_build(text, file)
    writelines(text, file);
    m = Model.fromFile(file, Linear=true);
    m.rho1 = 0.8;
    for e = ["e1", "e2", "e3"]
        m.("std_" + e) = 1;
    end
    for e = ["m1", "m2", "m3"]
        m.("std_" + e) = 0.1;
    end
    m = solve(m);
    m = steady(m);
end%
