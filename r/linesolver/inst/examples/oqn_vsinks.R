## oqn_vsinks -- the R twin of matlab/examples/basic/openQN/oqn_vsinks.m: two
## open classes leave a FCFS queue through one of two "virtual sinks", ROUTERS
## that forward to the one Sink, with class-dependent probabilities.
model  <- Network$new("model")
source <- Source$new(model, "Source")
queue  <- Queue$new(model, "Queue1", SchedStrategy$FCFS)
sink   <- Sink$new(model, "Sink")
vsink1 <- Router$new(model, "VSink1")
vsink2 <- Router$new(model, "VSink2")

c1 <- OpenClass$new(model, "Class1")
c2 <- OpenClass$new(model, "Class2")
source$set_arrival(c1, Exp(1.0))
queue$set_service(c1, Exp(100.0))
source$set_arrival(c2, Exp(1.0))
queue$set_service(c2, Exp(100.0))

P <- model$init_routing_matrix()
P$set(c1, source, queue, 1.0)
P$set(c1, queue, vsink1, 0.6)
P$set(c1, queue, vsink2, 0.4)
P$set(c1, vsink1, sink, 1.0)
P$set(c1, vsink2, sink, 1.0)
P$set(c2, source, queue, 1.0)
P$set(c2, queue, vsink1, 0.1)
P$set(c2, queue, vsink2, 0.9)
P$set(c2, vsink1, sink, 1.0)
P$set(c2, vsink2, sink, 1.0)
model$link(P)
model
