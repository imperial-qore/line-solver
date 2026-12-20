## fj_cs_prefork -- the R twin of matlab/examples/basic/forkJoin/fj_cs_prefork.m:
## a CLOSED fork/join with CLASS SWITCHING before the Fork. A class1 job leaving
## Delay1 becomes class2 for its visit to Delay2, and switches back to class1
## on its way into the Fork. class2 also starts with ten jobs of its own.
model <- Network$new("model")
delay  <- Delay$new(model, "Delay1")
delay2 <- Delay$new(model, "Delay2")
q1 <- Queue$new(model, "Queue1", SchedStrategy$PS)
q2 <- Queue$new(model, "Queue2", SchedStrategy$PS)
fork <- Fork$new(model, "Fork")
join <- Join$new(model, "Join", fork)

c1 <- ClosedClass$new(model, "class1", 10, delay, 0)
c2 <- ClosedClass$new(model, "class2", 10, delay, 0)
q1$set_service(c1, Exp(1.0))
q2$set_service(c1, Exp(1.0))
delay$set_service(c1, Exp(0.5))
delay$set_service(c2, Exp(0.5))
delay2$set_service(c2, Exp(2))

P <- model$init_routing_matrix()
P$set(c1, c2, delay, delay2, 1.0)
P$set(c2, c1, delay2, fork, 1.0)
P$set(c1, c1, fork, q1, 1.0)
P$set(c1, c1, fork, q2, 1.0)
P$set(c1, c1, q1, join, 1.0)
P$set(c1, c1, q2, join, 1.0)
P$set(c1, c1, join, delay, 1.0)
model$link(P)
model
