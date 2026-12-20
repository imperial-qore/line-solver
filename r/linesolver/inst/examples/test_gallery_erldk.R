## test_gallery_erldk -- the R twin of gallery_erldk() with its default k = 2:
## Erlang arrivals, deterministic service, two servers.
k <- 2
model  <- Network$new("Erl/D/k")
source <- Source$new(model, "mySource")
queue  <- Queue$new(model, "myQueue", SchedStrategy$FCFS)
sink   <- Sink$new(model, "mySink")

cls <- OpenClass$new(model, "myClass")
source$set_arrival(cls, Erlang(5 / 1, 5))   # Erlang.fitMeanAndOrder(1, 5)
queue$set_service(cls, Det(2 / k))
queue$set_number_of_servers(k)

model$link(serial_routing(source, queue, sink))
model
