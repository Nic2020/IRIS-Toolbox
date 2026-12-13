# Changelog

All changes to the toolbox since the upstream Iris Toolbox for Matlab
([IRIS-Solutions-Team/IRIS-Toolbox](https://github.com/IRIS-Solutions-Team/IRIS-Toolbox)),
following [semantic versioning](https://semver.org). The release number reported by
`iris.release` stays 20230622.

## Unreleased

- Tests in `tests/`, written with the Matlab unit test framework, run with `buildtool test`
  (new `buildfile.m`); first test file `test_kalman_triangular.m` for the `Triangular` option.
  How to add a test: `tests/README.md`.
- Runnable examples in `examples/`: `demo_equation_order.m` and `demo_equation_order_panel.m`.
- `iris.startup` no longer puts the folders `tests` and `examples` on the search path
  (`+iris/pathManager.m`).
- Fix: when `iris.startup` removes another copy of the toolbox from the search path, it now also
  removes that copy's `dates/DaterConstructors` or `dates/NumericConstructors` folder, which was
  left behind (`+iris/pathManager.m`; test `tests/test_path_manager.m`).
- The tests run on GitHub for every push to `main` and every pull request
  (`.github/workflows/test.yml`). The upstream release workflows, which served the original
  team's release process only, are removed.
- Fix: `kalmanFilter` no longer stops with an index error on a model
  with transition variables marked as observed (`x@`). The data of those variables are read in
  place of the measurement variables, as the filter expects; `estimate` prepares its data the same
  way (`Legacy/@model/getKalmanDataNames.m`;
  test `tests/test_observed_transition.m`; issue #1).

## 1.0.0 (2026-12-12)

Base: upstream `bleeding` at `0a1bd29d` (2024-04-17), which is Release 20230622 plus 12 later
upstream commits.

- **New option `Triangular` in `kalmanFilter`** (default `true`, unchanged behaviour). With
  `Triangular=false`, the Kalman filter for stationary models runs in the model's own state
  variables instead of the triangular coordinates of the solution. The triangular coordinates can
  mix variables with very different variances, which costs accuracy; the result can then depend
  on the order of the equations in the model file. The initial MSE is computed by doubling, with
  an error if it does not converge. Available for stationary models with no transition
  variables declared as measurement variables. Proposed upstream as
  [IRIS-Toolbox#423](https://github.com/IRIS-Solutions-Team/IRIS-Toolbox/pull/423).
- Fork notice in `README.md`, modification line in `licence.txt`, this file and `VERSION`.
