## test_gallery_mm1_ps_reentrant -- the R twin of gallery_mm1_ps_reentrant(): the reentrant M/M/1 under PROCESSOR SHARING. A Class1 job leaving the queue
## re-enters it as Class2 (a class switch in the routing matrix).
model  <- Network$new("M/M/1")
source <- Source$new(model, "Source")
queue  <- Queue$new(model, "Queue", SchedStrategy$PS)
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
