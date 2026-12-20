## test_gallery_mmk -- the R twin of gallery_mmk() with its default k = 2:
## the first MULTISERVER station here, set through set_number_of_servers.
model  <- Network$new("M/M/k")
source <- Source$new(model, "mySource")
queue  <- Queue$new(model, "myQueue", SchedStrategy$FCFS)
sink   <- Sink$new(model, "mySink")

cls <- OpenClass$new(model, "myClass")
source$set_arrival(cls, Exp(1))
queue$set_service(cls, Exp(2))
queue$set_number_of_servers(2)

model$link(serial_routing(source, queue, sink))
model
