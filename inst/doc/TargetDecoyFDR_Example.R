## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(
  echo = TRUE,
  message = FALSE
)

## ----libraries----------------------------------------------------------------
library(prozor)
library(dplyr)
library(ggplot2)

## ----targetdecoy, fig.cap = "Score distributions of decoy (black line) and forward (blue line) hits; the dashed line is the score threshold. TN true negative, FP false positive, FN false negative, TP true positive.", echo = FALSE, fig.width=6, fig.height=4----
threshold <- 3.5
regions <- function(hits, mean) {
  below <- seq(0, threshold, by = 0.05)
  above <- seq(threshold, 10, by = 0.05)
  data.frame(
    hits = hits,
    score = c(below, above),
    density = dnorm(c(below, above), mean = mean, sd = 1),
    side = rep(c("below", "above"), c(length(below), length(above)))
  )
}
dens <- rbind(regions("decoy", 3), regions("forward", 5))
classes <- c(decoy.below = "TN", decoy.above = "FP", forward.below = "FN", forward.above = "TP")
dens$class <- factor(classes[paste(dens$hits, dens$side, sep = ".")], levels = c("TN", "FP", "FN", "TP"))
ggplot(dens, aes(x = score, y = density)) +
  geom_area(aes(fill = class, group = interaction(hits, side)), position = "identity", alpha = 0.5) +
  geom_line(aes(colour = hits, group = hits)) +
  geom_vline(xintercept = threshold, linetype = "dashed") +
  scale_fill_manual(values = c(TN = "grey80", FP = "#D55E00", FN = "#56B4E9", TP = "#0072B2")) +
  scale_colour_manual(values = c(decoy = "black", forward = "#0072B2")) +
  labs(x = "score (larger is better)", y = "density", fill = NULL, colour = NULL)

## -----------------------------------------------------------------------------
data(fdr_sample)
knitr::kable(head(fdr_sample))

## -----------------------------------------------------------------------------
table(grepl("^REV_", fdr_sample$protein_id))

## ----fig.width=7, fig.height=6------------------------------------------------
fdr1 <- TargetDecoyFDR$new(fdr_sample$score, decoy_hit = grepl("^REV_", fdr_sample$protein_id), larger_better = FALSE)
fdr1
fdr1$plot()

## -----------------------------------------------------------------------------
knitr::kable(head(fdr1$table))

## ----fig.width=7, fig.height=4------------------------------------------------
fdr_curves <- data.frame(
  score = rep(fdr1$table$score, 2),
  fdr = 100 * c(fdr1$table$fdr_simple, fdr1$table$q_value_fdr_simple),
  curve = rep(c("SimpleFDR", "q-value"), each = fdr1$n)
)
ggplot(fdr_curves, aes(x = score, y = fdr, colour = curve)) +
  geom_line() +
  coord_cartesian(xlim = c(0, 0.002), ylim = c(0, 0.05)) +
  scale_colour_manual(values = c(SimpleFDR = "black", "q-value" = "#E69F00")) +
  labs(x = "score (smaller is better)", y = "FDR (%)", colour = NULL)

## -----------------------------------------------------------------------------
(score_05_concatenated <- fdr1$score_at(q_value = 0.05, method = "fdr_concatenated"))
dim(filter(fdr_sample, score <= score_05_concatenated))

(score_01_concatenated <- fdr1$score_at(q_value = 0.01, method = "fdr_concatenated"))
dim(filter(fdr_sample, score <= score_01_concatenated))

(score_01_simple <- fdr1$score_at(q_value = 0.01, method = "fdr_simple"))
dim(filter(fdr_sample, score <= score_01_simple))

## -----------------------------------------------------------------------------
knitr::kable(head(data.frame(id = fdr_sample$protein_id[fdr1$table$order], fdr1$table)))

## -----------------------------------------------------------------------------
fdr1 <- TargetDecoyFDR$new(
  fdr_sample$score,
  decoy_hit = grepl("^REV_", fdr_sample$protein_id),
  larger_better = FALSE,
  id = fdr_sample$protein_id
)
knitr::kable(head(fdr1$table))

## -----------------------------------------------------------------------------
sessionInfo()

