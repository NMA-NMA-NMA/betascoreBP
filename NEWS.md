# betascoreBP 0.1.1

* Reference completed with its arXiv version, Martin (2023), arXiv:2301.07245v2,
  <https://arxiv.org/abs/2301.07245v2>, and title of the citation updated to
  that of this version. No change in the functions.

# betascoreBP 0.1.0

* First version.
* `bstest()`, the Breusch-Pagan, Koenker and orthogonalized Koenker
  beta-score tests, returning an object of class `"htest"`.
* `bspath()`, the three test-statistics over a grid of values of the tuning
  parameter, with `print` and `plot` methods that leave the curves open where
  the minimum of the objective function passes from one solution of the
  estimating equations to another.
* `bsfit()`, the restricted minimum density power divergence estimator,
  computed from several starting values.
* `whiteterms()` and `bsare()`.
