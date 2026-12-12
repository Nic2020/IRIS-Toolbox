# Changes from upstream

This fork follows [semantic versioning](https://semver.org). Each entry lists what differs from
the upstream Iris Toolbox for Matlab
([IRIS-Solutions-Team/IRIS-Toolbox](https://github.com/IRIS-Solutions-Team/IRIS-Toolbox)).
The original release number reported by `iris.release` stays 20230622.

## 1.0.0 (unreleased)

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
