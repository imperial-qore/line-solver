## fj_delays -- the R twin of matlab/examples/basic/forkJoin/fj_delays.m: a CLOSED
## fork/join over two FCFS queues, reached through two Delays in series.
model <- Network$new("model")
delay  <- Delay$new(model, "Delay1")
delay2 <- Delay$new(model, "Delay2")
q1 <- Queue$new(model, "Queue1", SchedStrategy$FCFS)
q2 <- Queue$new(model, "Queue2", SchedStrategy$FCFS)
fork <- Fork$new(model, "Fork")
join <- Join$new(model, "Join", fork)

cls <- ClosedClass$new(model, "class1", 10, delay, 0)
q1$set_service(cls, Exp(1.0))
q2$set_service(cls, Exp(1.0))
delay$set_service(cls, Exp(0.5))
delay2$set_service(cls, Exp(2))

P <- model$init_routing_matrix()
P$set(cls, delay, delay2, 1.0)
P$set(cls, delay2, fork, 1.0)
P$set(cls, fork, q1, 1.0)
P$set(cls, fork, q2, 1.0)
P$set(cls, q1, join, 1.0)
P$set(cls, q2, join, 1.0)
P$set(cls, join, delay, 1.0)
model$link(P)
model
