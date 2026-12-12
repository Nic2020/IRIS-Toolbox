%% Default path bit-for-bit: run once with the unpatched IRIS and once with the patched one
% Saves every numeric output of kalmanFilter with default options (no Triangular argument) on
% synthetic models, then, when both files exist, compares them with isequaln.
% Env CHECK_OUT: the .mat file to write (one per IRIS version); CHECK_OTHER: the file to compare with.
% Run with run("tests/check_default_bitwise.m") from the toolbox root, so that tests/private is visible.

tmp = tempname();  mkdir(tmp);
range = qq(2000, 1):qq(2024, 4);
base = [
    "!transition-variables";  "    x1, x2, x3, p, q, s, z"
    "!transition-shocks";  "    e1, e2, e3"
    "!measurement-variables";  "    y1, y2, y3"
    "!measurement-shocks";  "    m1, m2, m3"
    "!transition-equations"
    "    x1 = 0.8*x1{-1} - 0.4*x2{-1} + e1;"
    "    x2 = 0.5*x1{-1} + 0.7*x2{-1} + e2;"
    "    x3 = 0.6*x3{-1} + 0.5*x1{-1} + e3;"
    "    p = 0.95*p{+1} + 0.1*x1 + 0.1*x3;"
    "    q = 0.5*q{-1} + 0.3*p;"
    "    s = x1 - x3 + 0.5*q;"
    "    z = s{-1};"
    "!measurement-equations"
    "    y1 = x1 + m1;";  "    y2 = s + p + m2;";  "    y3 = z + q + m3;"
];
fixtures = {base, replace(base, "x3 = 0.6*x3{-1}", "x3 = x3{-1}")};   % stationary; with a unit root
args = {"OutputData", ["predict", "filter", "smooth"], "MeanOnly", false, "ReturnStd", true, ...
    "ReturnMse", true, "ReturnMedian", true, "FlatOutput", false, "Ahead", 2};
names = strings(0, 1);  values = {};
for k = 1:numel(fixtures)
    file = fullfile(tmp, "f" + k + ".model");  writelines(fixtures{k}, file);
    m = Model.fromFile(file, Linear=true);
    for e = ["e1", "e2", "e3"], m.("std_" + e) = 1; end
    for e = ["m1", "m2", "m3"], m.("std_" + e) = 0.1; end
    m = solve(m);  m = steady(m);
    rng(2);  d = zerodb(m, range);
    for e = reshape(string(get(m, "eList")), 1, []), d.(e)(range) = m.("std_" + e)*randn(numel(range), 1); end
    sim = simulate(m, d, range, Anticipate=false);
    obs = struct("y1", sim.y1, "y2", sim.y2, "y3", sim.y3);
    for relative = [true, false]
        [out, ~, info] = kalmanFilter(m, obs, range, args{:}, "Relative", relative);
        [n, v] = flatten_output(out, "f" + k + "_r" + relative);
        names = [names; n; "f" + k + "_r" + relative + "_mll"]; %#ok<AGROW>
        values = [values; v; {info.MinusLogLik}]; %#ok<AGROW>
    end
end
save(getenv("CHECK_OUT"), "names", "values");
fprintf("[bitwise] %s: %d arrays saved (IRIS at %s)\n", getenv("CHECK_OUT"), numel(names), iris.root());
other = getenv("CHECK_OTHER");
if other ~= "" && isfile(other)
    o = load(other);
    same = isequal(o.names, names) && all(cellfun(@isequaln, o.values, values));
    fprintf("[bitwise] identical to %s: %d\n", other, same);
    assert(same, "check:Bitwise", "Default outputs differ between the two IRIS versions.");
end
