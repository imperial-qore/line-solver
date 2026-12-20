## oqn_multichain_cs -- the R twin of
## matlab/examples/basic/openQN/oqn_multichain_cs.m: five open classes through
## a four-queue line, with CLASS SWITCHING at the first queue that pairs the
## classes into chains (InteractiveA <-> InteractiveB, BatchA <-> BatchB).
## Exp.fitMean(m) is Exp(1/m).
model <- Network$new("oqn_multichain")
src  <- Source$new(model, "RequestSource")
rtr  <- Queue$new(model, "Router", SchedStrategy$FCFS)
web  <- Queue$new(model, "WebCache", SchedStrategy$PS)
app  <- Queue$new(model, "AppServer", SchedStrategy$FCFS)
dat  <- Queue$new(model, "DataServer", SchedStrategy$PS)
sink <- Sink$new(model, "ResponseSink")

nm <- c("InteractiveA", "InteractiveB", "BatchA", "BatchB", "RealTime")
cl <- lapply(nm, function(n) OpenClass$new(model, n, 0))
means <- list(rtr = c(0.15, 0.18, 0.2, 0.22, 0.1),
              web = c(0.3, 0.35, 1.0, 1.2, 0.2),
              app = c(0.5, 0.6, 1.5, 1.8, 0.3),
              dat = c(0.4, 0.45, 0.8, 1.0, 0.25))
st <- list(rtr = rtr, web = web, app = app, dat = dat)
for (k in names(st)) for (r in 1:5) st[[k]]$set_service(cl[[r]], Exp(1 / means[[k]][r]))
lam <- c(0.3, 0.1, 0.15, 0.12, 0.2)
for (r in 1:5) src$set_arrival(cl[[r]], Exp(lam[r]))

P <- model$init_routing_matrix()
## the class pair (r, s) and the probability of r -> s at the Router
sw <- list(c(1, 1, 0.6), c(1, 2, 0.4), c(2, 2, 0.7), c(2, 1, 0.3),
           c(3, 3, 0.5), c(3, 4, 0.5), c(4, 4, 0.6), c(4, 3, 0.4), c(5, 5, 1))
for (r in 1:5) {
  P$set(cl[[r]], src, rtr, 1)
  P$set(cl[[r]], web, app, 1)
  P$set(cl[[r]], app, dat, 1)
  P$set(cl[[r]], dat, sink, 1)
}
for (e in sw) P$set(cl[[e[1]]], cl[[e[2]]], rtr, web, e[3])
model$link(P)
model
