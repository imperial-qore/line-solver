## fj_threebranches -- the R twin of
## matlab/examples/basic/forkJoin/fj_threebranches.m: a CLOSED fork/join with
## two classes, one branch through Queue1 and one through Queue2 then Queue3.
model  <- Network$new("model")
delay  <- Delay$new(model, "Delay1")
q1     <- Queue$new(model, "Queue1", SchedStrategy$PS)
q2     <- Queue$new(model, "Queue2", SchedStrategy$PS)
q3     <- Queue$new(model, "Queue3", SchedStrategy$PS)
fork   <- Fork$new(model, "Fork")
join   <- Join$new(model, "Join", fork)

c1 <- ClosedClass$new(model, "class1", 10, delay, 0)
c2 <- ClosedClass$new(model, "class2", 10, delay, 0)

q1$set_service(c1, Exp(1.5))
q2$set_service(c1, Exp(1.1))
q3$set_service(c1, Exp(2.5))
delay$set_service(c1, Exp(0.5))
q1$set_service(c2, Exp(2.8))
q2$set_service(c2, Exp(3))
q3$set_service(c2, Exp(1.0))
delay$set_service(c2, Exp(0.8))

P <- model$init_routing_matrix()
for (cls in list(c1, c2)) {
  P$set(cls, delay, fork, 1.0)
  P$set(cls, fork, q1, 1.0)
  P$set(cls, fork, q2, 1.0)
  P$set(cls, q2, q3, 1.0)
  P$set(cls, q3, join, 1.0)
  P$set(cls, q1, join, 1.0)
  P$set(cls, join, delay, 1.0)
}
model$link(P)
model
