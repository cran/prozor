## -----------------------------------------------------------------------------
library(prozor)
library(ggplot2)

## -----------------------------------------------------------------------------
data("masses")
cdsw_const <- Cdsw$new(masses, n_bins = 25, method = "constant")
cdsw_const
cdsw_const$plot()

## ----results='markup'---------------------------------------------------------
knitr::kable(cdsw_const$as_table())

## -----------------------------------------------------------------------------
const_error <- cdsw_const$error()

## -----------------------------------------------------------------------------
cdsw_quantile <- Cdsw$new(masses, n_bins = 25, method = "quantile")
cdsw_quantile

## -----------------------------------------------------------------------------
cdsw_quantile$plot()

## ----results='markup'---------------------------------------------------------
knitr::kable(cdsw_quantile$as_table())

## -----------------------------------------------------------------------------
quantile_error <- cdsw_quantile$error()

## ----fig.width=7, fig.height=4------------------------------------------------
optimized <- cdsw_quantile$optimize_windows(min_count = 10)
knitr::kable(optimized)
plot_windows(optimized, masses)

## -----------------------------------------------------------------------------
cdsw_mixed <- Cdsw$new(masses, n_bins = 25, method = "mixture", max_window = 100)
cdsw_mixed
cdsw_mixed$plot_breaks()

## -----------------------------------------------------------------------------
cdsw_mixed$plot()

## ----results='markup'---------------------------------------------------------
knitr::kable(cdsw_mixed$as_table())

## ----fig.width=7, fig.height=4------------------------------------------------
optimized <- cdsw_mixed$optimize_windows(min_count = 10)
knitr::kable(optimized)
plot_windows(optimized, masses)

## -----------------------------------------------------------------------------
mixed_error <- cdsw_mixed$error()

## ----fig.width=6, fig.height=3------------------------------------------------
errors <- data.frame(
  method = factor(rep(c("constant", "quantile", "mixture"), 2), levels = c("constant", "quantile", "mixture")),
  metric = rep(c("Manhattan distance", "Euclidean distance"), each = 3),
  value = c(
    const_error$manhattan, quantile_error$manhattan, mixed_error$manhattan,
    const_error$euclidean, quantile_error$euclidean, mixed_error$euclidean
  )
)
ggplot(errors, aes(x = method, y = value)) +
  geom_col(fill = "#0072B2") +
  geom_text(aes(label = signif(value, 2)), vjust = -0.3, size = 3) +
  facet_wrap(~metric, scales = "free_y") +
  labs(x = NULL, y = "deviation from equal counts")

## ----sessionInfo, echo=FALSE--------------------------------------------------
sessionInfo()

