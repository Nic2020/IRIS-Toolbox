> [!NOTE]
> **This is an independently maintained continuation of the Iris Toolbox for Matlab**, a
> personal project. It is not affiliated with, supported by or endorsed by the Iris Solutions
> Team.
>
> - Active development of the original Matlab toolbox ended in 2024. The original repository is
>   [IRIS-Solutions-Team/IRIS-Toolbox](https://github.com/IRIS-Solutions-Team/IRIS-Toolbox), and
>   the team now develops the Python package
>   [irispie](https://github.com/IRIS-Solutions-Team/irispie).
> - The maintained code is on `main`. It starts from the upstream `bleeding` branch (Release
>   20230622 plus later fixes); the `bleeding` branch here stays an untouched copy of upstream.
> - Every change is listed in [CHANGES.md](CHANGES.md). The version is in [VERSION](VERSION)
>   and follows [semantic versioning](https://semver.org); the release number reported by
>   `iris.release` (20230622) is kept unchanged so existing code that checks it keeps working.
> - Tests are in [tests](tests/README.md) (run `buildtool test` from the toolbox root) and
>   runnable examples in `examples`; neither folder is put on the search path.
> - Questions and bug reports go to the
>   [issues](https://github.com/Nic2020/IRIS-Toolbox/issues) of this repository, not to the
>   original team.
> - Licence: the original BSD 3-clause licence, see [licence.txt](licence.txt).

# Iris Toolbox for macroeconomic modeling

The Iris Toolbox is a macroeconomic modeling package for
[Matlab](https://www.mathworks.com) developed by the Iris Solutions Team since
2001.

Iris provides tools to support the typical workflows in the theoretical development
and practical operation of macroeconomic models and model-based production frameworks. 
In a seamless command line oriented interface, the toolbox integrates the following four broad areas:

#### [Structural modeling tools](StructuralModeling/index.md)
> 
> Tools for development, implementation, diagnosis, and operation of advanced macro
> models, including nonlinear nonstationary models with forward-looking
> (model-consistent, rational) expectations, or systems of nonlinear
> empirical equations.
> 

#### [Time series modeling](TimeSeriesModeling/index.md)
> 
> Tools for estimation, diagnosis and operation of empirical univariate and
> multivariate time series models with focus on dimension reduction, such
> as VAR, bayesian VAR or dynamic factor models.
> 

#### [Data management](DataManagement/index.md)
> 
> Data management and time series processing functions optimized for use in
> practical macroeconomic models.
> 


#### [Reporting](Reporting/index.md)
> 
> Frameworks for the on-screen and HTML visualization of results.
> 

---

Furthermore, Iris offers a number of utility functions to make
macroeconomic modeling more convenient in Matlab:


#### [Shrinkage estimation](ShrinkageEstimation/index.md)
>
> Shrinkage estimation tools include bayesian techniques with individual
> and system priors for structural models, and prior dummy observations for vector autoregression
> models.
> 


#### [Utilities](Utilities/index.md)
> 
> Utilities to support data visualization and text processing.
> 

