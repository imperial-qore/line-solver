## test_gallery_mm1_reentrant -- the R twin of gallery_mm1_reentrant(): the
## first CLASS SWITCH here, carried by the routing matrix rather than by a
## ClassSwitch node. A Class1 job leaving the queue re-enters it as Class2 and
## then leaves the network; Class2 has no external arrivals (Disabled).
model  <- Network$new("M/M/1-Reentrant")
source <- Source$new(model, "Source")
queue  <- Queue$new(model, "Queue", SchedStrategy$FCFS)
sink   <- Sink$new(model, "Sink")

c1 <- OpenClass$new(model, "Class1")
c2 <- OpenClass$new(model, "Class2")
source$set_arrival(c1, Exp(1))
source$set_arrival(c2, Disabled())
queue$set_service(c1, Exp(2))
queue$set_service(c2, Exp(3))

P <- model$init_routing_matrix()
P$set(c1, c1, source, queue, 1)
P$set(c1, c2, queue, queue, 1)
P$set(c2, c2, queue, sink, 1)
model$link(P)
model
