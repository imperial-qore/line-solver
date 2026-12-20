## test_gallery_erlm1 -- the R twin of gallery_erlm1(): Erlang arrivals into an
## exponential FCFS server.
##
## Erlang.fitMeanAndOrder(1, 5) is Erlang(5/1, 5): the PHASE rate is the order
## over the mean, which is the `lambda` R's Erlang() takes.
model  <- Network$new("Er/M/1")
source <- Source$new(model, "mySource")
queue  <- Queue$new(model, "myQueue", SchedStrategy$FCFS)
sink   <- Sink$new(model, "mySink")

cls <- OpenClass$new(model, "myClass")
source$set_arrival(cls, Erlang(5 / 1, 5))
queue$set_service(cls, Exp(2))

model$link(serial_routing(source, queue, sink))
model
