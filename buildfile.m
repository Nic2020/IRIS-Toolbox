function plan = buildfile
% Build tasks of the toolbox. Run from the toolbox root:
%
%   buildtool test     start the toolbox from this folder and run every test in tests/
%
% Requires Matlab R2022b or later.

plan = buildplan(localfunctions);
plan.DefaultTasks = "test";

end%


function testTask(context)
    % Start the toolbox from this folder and run every test in tests/
    root = context.Plan.RootFolder;
    addpath(root);
    iris.startup("silent");
    results = runtests(fullfile(root, "tests"));
    disp(table(results));
    assertSuccess(results);
end%
