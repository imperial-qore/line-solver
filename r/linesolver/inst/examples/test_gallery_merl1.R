## test_gallery_merl1 -- the R twin of gallery_merl1(): Poisson arrivals into an
## Erlang FCFS server.
##
## Erlang.fitMeanAndOrder(0.5, 2) is Erlang(2/0.5, 2).
model  <- Network$new("M/E/1")
source <- Source$new(model, "mySource")
queue  <- Queue$new(model, "myQueue", SchedStrategy$FCFS)
sink   <- Sink$new(model, "mySink")

cls <- OpenClass$new(model, "myClass")
source$set_arrival(cls, Exp(1))
queue$set_service(cls, Erlang(2 / 0.5, 2))

model$link(serial_routing(source, queue, sink))
model
