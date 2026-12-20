## fj_asymm -- the R twin of matlab/examples/basic/forkJoin/fj_asymm.m: a CLOSED
## fork/join with ASYMMETRIC branches, one through Queue1 and one through Queue2
## then Queue3, all FCFS.
model <- Network$new("model")
delay <- Delay$new(model, "Delay1")
q1 <- Queue$new(model, "Queue1", SchedStrategy$FCFS)
q2 <- Queue$new(model, "Queue2", SchedStrategy$FCFS)
q3 <- Queue$new(model, "Queue3", SchedStrategy$FCFS)
fork <- Fork$new(model, "Fork")
join <- Join$new(model, "Join", fork)

cls <- ClosedClass$new(model, "class1", 10, delay, 0)
q1$set_service(cls, Exp(1.0))
q2$set_service(cls, Exp(2.0))
q3$set_service(cls, Exp(1.0))
delay$set_service(cls, Exp(0.5))

P <- model$init_routing_matrix()
P$set(cls, delay, fork, 1.0)
P$set(cls, fork, q1, 1.0)
P$set(cls, fork, q2, 1.0)
P$set(cls, q1, join, 1.0)
P$set(cls, q2, q3, 1.0)
P$set(cls, q3, join, 1.0)
P$set(cls, join, delay, 1.0)
model$link(P)
model
