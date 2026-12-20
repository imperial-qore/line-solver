## fj_serialfjs_open -- the R twin of
## matlab/examples/basic/forkJoin/fj_serialfjs_open.m: two OPEN fork/join
## sections in SERIES, each over two FCFS queues, the first Join feeding the
## second Fork.
model <- Network$new("model")
source <- Source$new(model, "Source")
q1 <- Queue$new(model, "Queue1", SchedStrategy$FCFS)
q2 <- Queue$new(model, "Queue2", SchedStrategy$FCFS)
fork1 <- Fork$new(model, "Fork1")
join1 <- Join$new(model, "Join1", fork1)
q3 <- Queue$new(model, "Queue3", SchedStrategy$FCFS)
q4 <- Queue$new(model, "Queue4", SchedStrategy$FCFS)
fork2 <- Fork$new(model, "Fork2")
join2 <- Join$new(model, "Join2", fork2)
sink <- Sink$new(model, "Sink")

cls <- OpenClass$new(model, "class1")
source$set_arrival(cls, Exp(0.4))
for (q in list(q1, q2, q3, q4)) q$set_service(cls, Exp(1.0))

P <- model$init_routing_matrix()
P$set(cls, source, fork1, 1)
P$set(cls, fork1, q1, 1.0)
P$set(cls, fork1, q2, 1.0)
P$set(cls, q1, join1, 1.0)
P$set(cls, q2, join1, 1.0)
P$set(cls, join1, fork2, 1.0)
P$set(cls, fork2, q3, 1.0)
P$set(cls, fork2, q4, 1.0)
P$set(cls, q3, join2, 1.0)
P$set(cls, q4, join2, 1.0)
P$set(cls, join2, sink, 1.0)
model$link(P)
model
