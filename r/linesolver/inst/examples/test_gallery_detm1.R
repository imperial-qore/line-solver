## test_gallery_detm1 -- the R twin of gallery_detm1(): DETERMINISTIC
## interarrival times (Det(1)) into an exponential FCFS server.
model  <- Network$new("D/M/1")
source <- Source$new(model, "mySource")
queue  <- Queue$new(model, "myQueue", SchedStrategy$FCFS)
sink   <- Sink$new(model, "mySink")

cls <- OpenClass$new(model, "myClass")
source$set_arrival(cls, Det(1))
queue$set_service(cls, Exp(2))

model$link(serial_routing(source, queue, sink))
model
