## test_gallery_mm1 -- the R twin of LINE's gallery M/M/1.
##
## The names are the reference's own (mySource, myQueue, myClass) because the
## golden in goldens/baselines is keyed by them: a renamed station is a missing
## row, not a mismatched number.
model  <- Network$new("M/M/1")
source <- Source$new(model, "mySource")
queue  <- Queue$new(model, "myQueue", SchedStrategy$FCFS)
sink   <- Sink$new(model, "mySink")

cls <- OpenClass$new(model, "myClass")
source$set_arrival(cls, Exp(1.0))
queue$set_service(cls, Exp(2.0))

model$link(serial_routing(source, queue, sink))
model
