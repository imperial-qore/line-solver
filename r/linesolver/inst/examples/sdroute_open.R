## sdroute_open -- the R twin of
## matlab/examples/advanced/stateDepRouting/sdroute_open.m: Poisson(1) arrivals
## pass a Router that sends them ROUND-ROBIN to two FCFS Exp(2) queues, then
## leave. The links the reference declares with addLink are the routing matrix
## entries out of the Router (equal weights); the strategy that serves them is
## set on the Router.
model  <- Network$new("myModel")
source <- Source$new(model, "Source")
router <- Router$new(model, "Router")
queue1 <- Queue$new(model, "Queue1", SchedStrategy$FCFS)
queue2 <- Queue$new(model, "Queue2", SchedStrategy$FCFS)
sink   <- Sink$new(model, "Sink")

oclass <- OpenClass$new(model, "Class1", 0)
source$set_arrival(oclass, Exp(1))
queue1$set_service(oclass, Exp(2))
queue2$set_service(oclass, Exp(2))

P <- model$init_routing_matrix()
P$set(oclass, oclass, source, router, 1)
P$set(oclass, oclass, router, queue1, 0.5)
P$set(oclass, oclass, router, queue2, 0.5)
P$set(oclass, oclass, queue1, sink, 1)
P$set(oclass, oclass, queue2, sink, 1)
model$link(P)
router$set_routing_strategy(oclass, RoutingStrategy$RROBIN)
model

## The reference solves CTMC(model, 'exact', 'cutoff', 5) and prints
## getAvgNodeTable.
golden_view <- "node"
solver_options <- list(CTMC = list(method = "exact", cutoff = 5))
