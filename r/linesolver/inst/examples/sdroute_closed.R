## sdroute_closed -- the R twin of
## matlab/examples/advanced/stateDepRouting/sdroute_closed.m: one closed job
## leaves a Delay with hyperexponential think time (mean 1, SCV 25) and is sent
## ROUND-ROBIN over the Delay itself and two PS queues (Exp(1), Exp(2)), each of
## which returns it to the Delay. The links the reference declares with addLink
## are the routing matrix entries out of the Delay (equal weights); the strategy
## that serves them is set on the Delay.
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
model <- Network$new("model")
delay <- Delay$new(model, "Delay")
q1    <- Queue$new(model, "Queue1", SchedStrategy$PS)
q2    <- Queue$new(model, "Queue2", SchedStrategy$PS)

c1 <- ClosedClass$new(model, "Class1", 1, delay, 0)
delay$set_service(c1, fit_hyperexp(1, 25))
q1$set_service(c1, Exp(1))
q2$set_service(c1, Exp(2))

P <- model$init_routing_matrix()
P$set(c1, c1, delay, delay, 1 / 3)
P$set(c1, c1, delay, q1, 1 / 3)
P$set(c1, c1, delay, q2, 1 / 3)
P$set(c1, c1, q1, delay, 1)
P$set(c1, c1, q2, delay, 1)
model$link(P)
delay$set_routing_strategy(c1, RoutingStrategy$RROBIN)
model
