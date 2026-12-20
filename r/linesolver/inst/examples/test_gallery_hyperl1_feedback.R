## test_gallery_hyperl1_feedback -- the R twin of gallery_hyperl1_feedback():
## hyperexponential arrivals (SCV 64) into an Erlang FCFS queue with a 0.9
## SELF-LOOP. Erlang.fitMeanAndOrder(0.05, 5) is Erlang(5/0.05, 5).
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
model  <- Network$new("Hyper/Erl/1-Feedback")
source <- Source$new(model, "Source")
queue  <- Queue$new(model, "Queue", SchedStrategy$FCFS)
sink   <- Sink$new(model, "Sink")

cls <- OpenClass$new(model, "Class1")
source$set_arrival(cls, fit_hyperexp(1, 64))
queue$set_service(cls, Erlang(5 / 0.05, 5))

P <- model$init_routing_matrix()
P$set(cls, source, queue, 1)
P$set(cls, queue, queue, 0.9)
P$set(cls, queue, sink, 0.1)
model$link(P)
model
