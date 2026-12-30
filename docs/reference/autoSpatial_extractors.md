# Standard Extractor & Prediction Methods for autoSpatial

Standard Extractor & Prediction Methods for autoSpatial

## Usage

``` r
# S3 method for class 'autoSpatial'
coef(object, response = 1L, ...)

# S3 method for class 'autoSpatial'
vcov(object, type = c("sandwich", "observed"), response = 1L, ...)

# S3 method for class 'autoSpatial'
fitted(object, ...)

# S3 method for class 'autoSpatial'
predict(
  object,
  newdata = NULL,
  response = 1L,
  type = c("response", "link"),
  offset = NULL,
  ...
)

# S3 method for class 'autoSpatial'
nobs(object, ...)

# S3 method for class 'autoSpatial'
logLik(object, ...)

# S3 method for class 'autoSpatial'
formula(x, ...)

# S3 method for class 'autoSpatial'
terms(x, ...)

# S3 method for class 'autoSpatial'
model.frame(formula, ...)

# S3 method for class 'autoSpatial'
simulate(object, nsim = 1, seed = NULL, ...)
```

## Arguments

- object, x, formula:

  A fitted `"autoSpatial"` object.

- response:

  Integer index or name of response column (for multivariate fits).

- ...:

  Further arguments.

- type:

  For [`vcov()`](https://rdrr.io/r/stats/vcov.html): `"sandwich"`
  (default, spatial-block Huber–White) or `"observed"` (Schur-complement
  Fisher). For [`predict()`](https://rdrr.io/r/stats/predict.html):
  `"response"` or `"link"`.

- newdata:

  Optional new data frame or covariate matrix.
