## cqn_multichain_cs -- the R twin of
## matlab/examples/basic/closedQN/cqn_multichain_cs.m: five closed classes over a
## think-time Delay and three queues, with CLASS SWITCHING at the WebServer that
## pairs the classes into chains (HighPriorityA <-> HighPriorityB,
## RegularA <-> RegularB). ClosedClass(model, name, N, refstat) has priority 0.
## Exp.fitMean(m) is Exp(1/m).
model <- Network$new("cqn_multichain")
think <- Delay$new(model, "ThinkingTime")
web   <- Queue$new(model, "WebServer", SchedStrategy$FCFS)
app   <- Queue$new(model, "AppServer", SchedStrategy$PS)
dat   <- Queue$new(model, "DataServer", SchedStrategy$FCFS)

nm <- c("HighPriorityA", "HighPriorityB", "RegularA", "RegularB", "Background")
pop <- c(2, 1, 3, 2, 2)
cl <- lapply(1:5, function(r) ClosedClass$new(model, nm[r], pop[r], think, 0))
means <- list(think = c(1.5, 1.6, 2.0, 2.1, 3.0),
              web = c(0.4, 0.42, 0.5, 0.52, 0.8),
              app = c(0.7, 0.75, 0.9, 0.95, 1.2),
              dat = c(0.5, 0.52, 0.6, 0.62, 1.0))
st <- list(think = think, web = web, app = app, dat = dat)
for (k in names(st)) for (r in 1:5) st[[k]]$set_service(cl[[r]], Exp(1 / means[[k]][r]))

P <- model$init_routing_matrix()
for (r in 1:5) {
  P$set(cl[[r]], think, web, 1)
  P$set(cl[[r]], app, dat, 1)
  P$set(cl[[r]], dat, think, 1)
}
## the class pair (r, s) and the probability of r -> s at the WebServer
sw <- list(c(1, 1, 0.7), c(1, 2, 0.3), c(2, 2, 0.75), c(2, 1, 0.25),
           c(3, 3, 0.65), c(3, 4, 0.35), c(4, 4, 0.7), c(4, 3, 0.3), c(5, 5, 1))
for (e in sw) P$set(cl[[e[1]]], cl[[e[2]]], web, app, e[3])
model$link(P)
model

## The reference prints getAvgChainTable, and that is what the golden holds. Its
## MVA runs at SolverMVA's own iter_tol (mvaOptions), which is the default here.
golden_view <- "chain"
