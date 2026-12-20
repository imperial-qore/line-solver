## test_gallery_mhyp1_tandem -- the R twin of gallery_mhyp1_tandem(), which is
## gallery_mhyp1_linear() with its defaults n = 2,
## Umax = 0.9: two hyperexponential FCFS queues in series, both of mean 0.9
## (linspace(0.1, 0.9, 1) is the single value 0.9, then mirrored) and SCV n.
## HyperExp.fitMeanAndSCV(MEAN, SCV) is map_hyperexp(MEAN, SCV), spelled out
## with the reference's formulas and search: start from p = 0.99, take the
## first root, then the second, then retry with p/10 until the rates are a
## feasible (positive, finite) pair.
fit_hyperexp <- function(MEAN, SCV, p = 0.99) {
  E2 <- (1 + SCV) * MEAN^2
  Delta <- -4 * p * MEAN^2 + 4 * p^2 * MEAN^2 + 2 * E2 * p - 2 * E2 * p^2
  for (sgn in c(1, -1)) {
    mu2 <- (-2 * MEAN + 2 * p * MEAN + sgn * sqrt(Delta)) / (E2 * p - 2 * MEAN^2)
    mu1 <- mu2 * p / (p - 1 + MEAN * mu2)
    if (is.finite(mu1) && is.finite(mu2) && mu1 > 0 && mu2 > 0)
      return(HyperExp(c(p, 1 - p), c(mu1, mu2)))
  }
  if (p > 1e-6) return(fit_hyperexp(MEAN, SCV, p / 10))
  stop("map_hyperexp has no feasible fit", call. = FALSE)
}
n <- 2
Umax <- 0.9
means <- if (n / 2 == 1) Umax else seq(0.1, Umax, length.out = n / 2)
means <- c(means, rev(means))

model  <- Network$new("M/Hyp/1-Linear")
source <- Source$new(model, "mySource")
queues <- lapply(seq_len(n), function(i)
  Queue$new(model, paste0("Queue", i), SchedStrategy$FCFS))
sink   <- Sink$new(model, "mySink")

cls <- OpenClass$new(model, "myClass")
source$set_arrival(cls, Exp(1))
for (i in seq_len(n)) queues[[i]]$set_service(cls, fit_hyperexp(means[i], n))

model$link(serial_routing(c(list(source), queues, list(sink))))
model
