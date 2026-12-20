## test_gallery_hypm1 -- the R twin of gallery_hypm1(): hyperexponential
## arrivals (SCV 64) into an exponential FCFS server.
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
model  <- Network$new("H2/M/1")
source <- Source$new(model, "mySource")
queue  <- Queue$new(model, "myQueue", SchedStrategy$FCFS)
sink   <- Sink$new(model, "mySink")

cls <- OpenClass$new(model, "myClass")
source$set_arrival(cls, fit_hyperexp(1, 64))
queue$set_service(cls, Exp(2))

model$link(serial_routing(source, queue, sink))
model
