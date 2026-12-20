## test_gallery_um1 -- the R twin of gallery_um1(): UNIFORM interarrival times
## on [1, 2] into an exponential FCFS server, linked by an explicit routing
## matrix as the reference does.
model  <- Network$new("U/M/1")
source <- Source$new(model, "Source")
queue  <- Queue$new(model, "Queue", SchedStrategy$FCFS)
sink   <- Sink$new(model, "Sink")

cls <- OpenClass$new(model, "Class1")
source$set_arrival(cls, Uniform(1, 2))
queue$set_service(cls, Exp(2))

P <- model$init_routing_matrix()
P$set(cls, source, queue, 1)
P$set(cls, queue, sink, 1)
model$link(P)
model
