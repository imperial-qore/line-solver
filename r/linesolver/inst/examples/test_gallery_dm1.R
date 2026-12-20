## test_gallery_dm1 -- the R twin of gallery_dm1(): the D/M/1 queue of
## test_gallery_detm1 under the node and class names Source, Queue, Sink and
## Class1.
model  <- Network$new("D/M/1")
source <- Source$new(model, "Source")
queue  <- Queue$new(model, "Queue", SchedStrategy$FCFS)
sink   <- Sink$new(model, "Sink")

cls <- OpenClass$new(model, "Class1")
source$set_arrival(cls, Det(1))
queue$set_service(cls, Exp(2))

model$link(serial_routing(source, queue, sink))
model
