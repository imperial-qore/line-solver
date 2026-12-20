## test_gallery_mm1_ps -- processor sharing instead of FCFS. Same arrivals and
## same service, so any difference in the answer is the discipline.
model  <- Network$new("M/M/1-PS")
source <- Source$new(model, "mySource")
queue  <- Queue$new(model, "myQueue", SchedStrategy$PS)
sink   <- Sink$new(model, "mySink")

cls <- OpenClass$new(model, "myClass")
source$set_arrival(cls, Exp(1.0))
queue$set_service(cls, Exp(2.0))

model$link(serial_routing(source, queue, sink))
model
