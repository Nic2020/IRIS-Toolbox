function tests = test_observed_transition
% Tests of kalmanFilter on models with transition variables marked as observed (x@).
%
% A transition variable marked with @ is observed directly, with no measurement error: its
% data are read from the input data under its own name, and the model's measurement
% equations are not used. The same model with the variable measured through a measurement
% variable with a very small measurement error must give the same results.
%
% Run from the toolbox root: buildtool test (or runtests("tests") with the toolbox started).

tests = functiontests(localfunctions);

end%


function setupOnce(testCase)
    folder = tempname();
    mkdir(folder);
    testCase.addTeardown(@rmdir, folder, "s");
    testCase.TestData.folder = folder;
    testCase.TestData.range = qq(2001, 1):qq(2020, 4);
end%


function testIssueReproducer(testCase)
    % The model of the issue report (one observed transition variable, no measurement
    % variables) runs and returns a finite -logL
    text = [
        "!transition-variables"
        "    x@"
        "!transition-shocks"
        "    e"
        "!transition-equations"
        "    x = 0.8*x{-1} + e;"
    ];
    m = local_build(text, fullfile(testCase.TestData.folder, "issue.model"));
    range = qq(2001, 1):qq(2010, 4);
    rng(1);
    d = struct("x", Series(range, randn(numel(range), 1)));
    [out, ~, info] = kalmanFilter(m, d, range, OutputData="smooth", MeanOnly=false);
    verifyTrue(testCase, isfinite(info.MinusLogLik), "-logL should be finite");
    verifyEqual(testCase, out.Mean.x(range), d.x(range), "AbsTol", 1e-12, ...
        "The smoothed observed variable should equal its data");
end%


function testSameAsMeasurementVariable(testCase)
    % x1 marked as observed gives the same -logL and smoothed states as x1 measured through
    % y1 = x1 + m1 with std_m1 = 1e-6 (measured gap: -logL 3e-11, states 3e-12; tolerance 1e-8)
    folder = testCase.TestData.folder;
    range = testCase.TestData.range;
    transition = [
        "!transition-shocks"
        "    e1, e2"
        "!transition-equations"
        "    x1 = 0.8*x1{-1} - 0.3*x2{-1} + e1;"
        "    x2 = 0.4*x1{-1} + 0.6*x2{-1} + e2;"
    ];
    textObserved = ["!transition-variables"; "    x1@, x2"; transition];
    textMeasured = ["!transition-variables"; "    x1, x2"; transition
        "!measurement-variables"; "    y1"
        "!measurement-shocks"; "    m1"
        "!measurement-equations"; "    y1 = x1 + m1;"];
    mObserved = local_build(textObserved, fullfile(folder, "observed.model"));
    mMeasured = local_build(textMeasured, fullfile(folder, "measured.model"));
    mMeasured.std_m1 = 1e-6;

    rng(3);
    d = zerodb(mObserved, range);
    d.e1(range) = randn(numel(range), 1);
    d.e2(range) = randn(numel(range), 1);
    s = simulate(mObserved, d, range, Anticipate=false);
    s.x1(range(5:7)) = NaN;

    [outObserved, ~, infoObserved] = kalmanFilter(mObserved, struct("x1", s.x1), range, Relative=false, ...
        OutputData="smooth", MeanOnly=false);
    [outMeasured, ~, infoMeasured] = kalmanFilter(mMeasured, struct("y1", s.x1), range, Relative=false, ...
        OutputData="smooth", MeanOnly=false);

    verifyEqual(testCase, infoObserved.MinusLogLik, infoMeasured.MinusLogLik, "AbsTol", 1e-8, ...
        "-logL with x1@ and with y1 = x1 + m1");
    for n = ["x1", "x2"]
        verifyEqual(testCase, outObserved.Mean.(n)(range), outMeasured.Mean.(n)(range), ...
            "AbsTol", 1e-8, "Smoothed " + n + " with x1@ and with y1 = x1 + m1");
    end
end%


function testTriangularFalseRejected(testCase)
    % Triangular=false is not available with observed transition variables and says so
    text = [
        "!transition-variables"
        "    x@"
        "!transition-shocks"
        "    e"
        "!transition-equations"
        "    x = 0.8*x{-1} + e;"
    ];
    m = local_build(text, fullfile(testCase.TestData.folder, "rejected.model"));
    range = testCase.TestData.range;
    rng(1);
    d = struct("x", Series(range, randn(numel(range), 1)));
    message = "";
    try
        kalmanFilter(m, d, range, Triangular=false);
    catch err
        message = string(err.message);
    end
    verifySubstring(testCase, message, "marked as observables");
end%


%
% Local functions
%


function m = local_build(text, file)
    writelines(text, file);
    m = Model.fromFile(file, Linear=true);
    for e = reshape(string(get(m, "eList")), 1, [])
        m.("std_" + e) = 1;
    end
    m = solve(m);
    m = steady(m);
end%
