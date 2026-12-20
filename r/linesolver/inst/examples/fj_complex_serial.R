## fj_complex_serial -- the R twin of
## matlab/examples/basic/forkJoin/fj_complex_serial.m: a CLOSED fork/join with
## one class of 10 jobs; one branch runs Queue1 -> Queue4 -> Queue5 and the
## other Queue2 -> Queue3, all FCFS, before the Join returns to the Delay. The
## reference's single-class P = zeros(5) indexed by node is the class1 -> class1
## block here.
model  <- Network$new("model")
delay  <- Delay$new(model, "Delay1")
q1     <- Queue$new(model, "Queue1", SchedStrategy$FCFS)
q2     <- Queue$new(model, "Queue2", SchedStrategy$FCFS)
q3     <- Queue$new(model, "Queue3", SchedStrategy$FCFS)
q4     <- Queue$new(model, "Queue4", SchedStrategy$FCFS)
q5     <- Queue$new(model, "Queue5", SchedStrategy$FCFS)
fork   <- Fork$new(model, "Fork")
join   <- Join$new(model, "Join", fork)

c1 <- ClosedClass$new(model, "class1", 10, delay, 0)
q1$set_service(c1, Exp(1.0))
q2$set_service(c1, Exp(2.0))
q3$set_service(c1, Exp(1.0))
q4$set_service(c1, Exp(3.0))
q5$set_service(c1, Exp(0.8))
delay$set_service(c1, Exp(0.5))

P <- model$init_routing_matrix()
P$set(c1, delay, fork, 1.0)
P$set(c1, fork, q1, 1.0)
P$set(c1, fork, q2, 1.0)
P$set(c1, q1, q4, 1.0)
P$set(c1, q4, q5, 1.0)
P$set(c1, q5, join, 1.0)
P$set(c1, q2, q3, 1.0)
P$set(c1, q3, join, 1.0)
P$set(c1, join, delay, 1.0)
model$link(P)
model
