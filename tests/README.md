# Tests

Tests of the toolbox, written with the Matlab unit test framework. The folders `tests` and
`examples` are never put on the search path (`iris.startup` skips them), so their file names
cannot clash with your own code.

Run every test from the toolbox root:

```matlab
buildtool test
```

or, with the toolbox already started, `runtests("tests")`.

| File | What it tests |
|---|---|
| `test_kalman_triangular.m` | The `Triangular` option of `kalmanFilter`: against an exact reference, against the default, through `loglik` and `estimate`, with parameter variants, missing observations, overridden shock means and a unit root |
| `test_observed_transition.m` | `kalmanFilter` on models with transition variables marked as observed (`x@`): the reproducer of issue #1, the same results as measuring the variable through a measurement variable with a very small error, and `Triangular=false` rejecting such models |
| `test_path_manager.m` | The search path set up by `iris.startup`: `tests` and `examples` never added; removing another copy of the toolbox removes all its folders |
| `check_default_bitwise.m` | Not a test: compares the default outputs of `kalmanFilter`, bit for bit, between two versions of the toolbox (see the file) |
| `private/` | Helpers used by the tests: `reference_smoother.m` (an exact stacked least-squares smoother) and `flatten_output.m` |

## Adding a test

One file per topic, named `test_<topic>.m`, written as a function-based test: a main function
returning `functiontests(localfunctions)`, an optional `setupOnce`, and one local function per
test whose name starts with `test`. Use `verify...` with a tolerance and a message saying what
is compared. Build test models from text inside the test (see `test_kalman_triangular.m`), so
the tests need no data files.
