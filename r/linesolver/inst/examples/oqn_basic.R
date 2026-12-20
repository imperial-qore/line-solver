## oqn_basic -- the R twin of matlab/examples/basic/openQN/oqn_basic.m: an open
## class visiting a hyperexponential Delay and then an exponential FCFS queue.
## Nodes are declared in the reference's order (Delay, Queue1, Source, Sink),
## which is the order the routing matrix rows refer to.
model <- Network$new("model")
delay  <- Delay$new(model, "Delay")
queue  <- Queue$new(model, "Queue1", SchedStrategy$FCFS)
source <- Source$new(model, "Source")
sink   <- Sink$new(model, "Sink")

cls <- OpenClass$new(model, "Class1", 0)
## HyperExp(0.5, 3.0, 10.0): probability 0.5 on rate 3, else rate 10.
delay$set_service(cls, HyperExp(c(0.5, 0.5), c(3.0, 10.0)))
queue$set_service(cls, Exp(1))
source$set_arrival(cls, Exp(0.1))

## P{1,1} = [0,1,0,0; 0,0,0,1; 1,0,0,0; 0,0,0,0]
P <- model$init_routing_matrix()
P$set(cls, delay, queue, 1)
P$set(cls, queue, sink, 1)
P$set(cls, source, delay, 1)
model$link(P)
model
