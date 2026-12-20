## test_gallery_hyphyp1_reentrant -- the R twin of gallery_hyphyp1_reentrant(): hyperexponential
## arrivals and service at a TWO-SERVER FCFS queue, and a Class1 job re-enters
## it as Class2.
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
model  <- Network$new("Hyper/Hyper/1-Reentrant")
source <- Source$new(model, "Source")
queue  <- Queue$new(model, "Queue", SchedStrategy$FCFS)
queue$set_number_of_servers(2)
sink   <- Sink$new(model, "Sink")

c1 <- OpenClass$new(model, "Class1")
c2 <- OpenClass$new(model, "Class2")
source$set_arrival(c1, fit_hyperexp(1, 64))
source$set_arrival(c2, Disabled())
queue$set_service(c1, fit_hyperexp(0.5, 4))
queue$set_service(c2, Exp(3))

P <- model$init_routing_matrix()
P$set(c1, c1, source, queue, 1)
P$set(c1, c2, queue, queue, 1)
P$set(c2, c2, queue, sink, 1)
model$link(P)
model
