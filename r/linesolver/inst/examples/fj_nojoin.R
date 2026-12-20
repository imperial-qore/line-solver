## fj_nojoin -- the R twin of matlab/examples/basic/forkJoin/fj_nojoin.m: an OPEN
## Fork with NO Join. Each arrival is split into three tasks, one per PS queue,
## and every task leaves through the Sink on its own.
model <- Network$new("model")
source <- Source$new(model, "Source")
q1 <- Queue$new(model, "Queue1", SchedStrategy$PS)
q2 <- Queue$new(model, "Queue2", SchedStrategy$PS)
q3 <- Queue$new(model, "Queue3", SchedStrategy$PS)
fork <- Fork$new(model, "Fork")
sink <- Sink$new(model, "Sink")

cls <- OpenClass$new(model, "class1")
source$set_arrival(cls, Exp(0.5))
q1$set_service(cls, Exp(1.0))
q2$set_service(cls, Exp(2.0))
q3$set_service(cls, Exp(3.0))

P <- model$init_routing_matrix()
P$set(cls, source, fork, 1)
for (q in list(q1, q2, q3)) {
  P$set(cls, fork, q, 1.0)
  P$set(cls, q, sink, 1.0)
}
model$link(P)
model
