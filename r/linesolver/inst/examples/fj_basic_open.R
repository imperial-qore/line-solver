## fj_basic_open -- the R twin of matlab/examples/basic/forkJoin/fj_basic_open.m:
## the first FORK/JOIN here. Each arrival forks into one task per branch, the
## branches are served by two FCFS queues, and the Join paired with the Fork
## recombines them before the Sink.
model  <- Network$new("model")
source <- Source$new(model, "Source")
q1     <- Queue$new(model, "Queue1", SchedStrategy$FCFS)
q2     <- Queue$new(model, "Queue2", SchedStrategy$FCFS)
fork   <- Fork$new(model, "Fork")
join   <- Join$new(model, "Join", fork)
sink   <- Sink$new(model, "Sink")

cls <- OpenClass$new(model, "class1")
source$set_arrival(cls, Exp(0.05))
q1$set_service(cls, Exp(1.0))
q2$set_service(cls, Exp(2.0))

P <- model$init_routing_matrix()
P$set(cls, source, fork, 1)
P$set(cls, fork, q1, 1.0)
P$set(cls, fork, q2, 1.0)
P$set(cls, q1, join, 1.0)
P$set(cls, q2, join, 1.0)
P$set(cls, join, sink, 1.0)
model$link(P)
model
