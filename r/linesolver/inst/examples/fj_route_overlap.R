## fj_route_overlap -- the R twin of
## matlab/examples/basic/forkJoin/fj_route_overlap.m: a CLOSED fork/join with
## two classes of 10 jobs each whose routes OVERLAP completely (Delay1 -> Fork
## -> {Queue1, Queue2} -> Join -> Delay1) and differ only in their think times.
model  <- Network$new("model")
delay  <- Delay$new(model, "Delay1")
q1     <- Queue$new(model, "Queue1", SchedStrategy$FCFS)
q2     <- Queue$new(model, "Queue2", SchedStrategy$FCFS)
fork   <- Fork$new(model, "Fork")
join   <- Join$new(model, "Join", fork)

c1 <- ClosedClass$new(model, "class1", 10, delay, 0)
c2 <- ClosedClass$new(model, "class2", 10, delay, 0)
q1$set_service(c1, Exp(1.0))
q2$set_service(c1, Exp(2.0))
delay$set_service(c1, Exp(0.5))
q1$set_service(c2, Exp(1.0))
q2$set_service(c2, Exp(2.0))
delay$set_service(c2, Exp(0.2))

P <- model$init_routing_matrix()
for (cls in list(c1, c2)) {
  P$set(cls, cls, delay, fork, 1.0)
  P$set(cls, cls, fork, q1, 1.0)
  P$set(cls, cls, fork, q2, 1.0)
  P$set(cls, cls, q1, join, 1.0)
  P$set(cls, cls, q2, join, 1.0)
  P$set(cls, cls, join, delay, 1.0)
}
model$link(P)
model
