function tests = test_path_manager
% Tests of the search path set up by iris.startup (+iris/pathManager.m).
%
% Run from the toolbox root: buildtool test (or runtests("tests") with the toolbox started).

tests = functiontests(localfunctions);

end%


function testStartupSkipsTestsAndExamples(testCase)
    % The folders tests and examples are run, not called: iris.startup never adds them. (The
    % test runner itself puts tests on the path while it runs, so check the list of folders
    % iris.startup adds, not the path.) PathFixture restores the whole path when the test ends.
    root = iris.root();
    testCase.applyFixture(matlab.unittest.fixtures.PathFixture(root));
    added = string(iris.pathManager('addCurrentSubs', root, struct("NumericDailyDates", false)));
    verifyNotEmpty(testCase, added);
    verifyFalse(testCase, any(strcmpi(added, fullfile(root, "tests"))), "iris.startup adds tests");
    verifyFalse(testCase, any(strcmpi(added, fullfile(root, "examples"))), "iris.startup adds examples");
end%


function testCleanUpRemovesAnotherCopy(testCase)
    % Removing another copy of the toolbox from the path also removes its dates constructor
    % folders. The other copy is a minimal fake: a root with irisping.m and the dates folders.
    % PathFixture restores the whole path when the test ends.
    fake = tempname();
    mkdir(fullfile(fake, "dates", "DaterConstructors"));
    mkdir(fullfile(fake, "dates", "NumericConstructors"));
    mkdir(fullfile(fake, "Utilities"));
    writelines(["function irisping()"; "end"], fullfile(fake, "irisping.m"));
    testCase.addTeardown(@rmdir, fake, "s");
    folders = [
        string(fake)
        fullfile(fake, "Utilities")
        fullfile(fake, "dates")
        fullfile(fake, "dates", "DaterConstructors")
    ];
    testCase.applyFixture(matlab.unittest.fixtures.PathFixture(cellstr(folders)));

    iris.pathManager('cleanUp');

    entries = strsplit(path(), pathsep());
    for folder = reshape(folders, 1, [])
        verifyFalse(testCase, any(strcmpi(entries, folder)), "Still on the path: " + folder);
    end
end%
