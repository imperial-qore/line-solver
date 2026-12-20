## mqn_basic -- the R twin of matlab/examples/basic/mixedQN/mqn_basic.m: a MIXED
## network, a closed class of two jobs cycling Delay <-> Queue1 (circul(2)) and
## an open class Source -> Delay -> Queue1 -> Sink. Nodes are declared in the
## reference's order (Delay, Queue1, Source, Sink).
model <- Network$new("model")
delay  <- Delay$new(model, "Delay")
queue  <- Queue$new(model, "Queue1", SchedStrategy$PS)
source <- Source$new(model, "Source")
sink   <- Sink$new(model, "Sink")

cc <- ClosedClass$new(model, "ClosedClass", 2, delay, 0)
oc <- OpenClass$new(model, "OpenClass", 0)
delay$set_service(cc, Erlang(3, 2))
delay$set_service(oc, HyperExp(c(0.5, 0.5), c(3.0, 10.0)))
queue$set_service(cc, HyperExp(c(0.1, 0.9), c(1.0, 10.0)))
queue$set_service(oc, Exp(1))
source$set_arrival(oc, Exp(0.1))

P <- model$init_routing_matrix()
P$set(cc, delay, queue, 1)
P$set(cc, queue, delay, 1)
P$set(oc, delay, queue, 1)
P$set(oc, queue, sink, 1)
P$set(oc, source, delay, 1)
model$link(P)
model

## The reference solves CTMC(model, 'exact', options) with options.cutoff = 3.
solver_options <- list(CTMC = list(method = "exact", cutoff = 3))
