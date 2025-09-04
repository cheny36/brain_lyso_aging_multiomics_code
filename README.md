# Code repository for aging manuscript

This repository contains custom `R` code used for brain aging lysosome
multi-omics analysis.

## Log-normal batch correction

Natural-log transform a data set and then batch correct by estimating location
using trimmed mean and scale using standard deviation.

```r
xstar = lnbc(x, batch, conditions)
```

## Variable selection using random forest

```bash
R -e "install.packages('varReduct')"
```

```r
varReduct::varReduct(predictor_vars=x,
             response_var=y,
             ntree=20000,
             preprocess=F)
```
