## test_gallery_merlk -- the R twin of gallery_merlk() with its default k = 2:
## Poisson arrivals into a TWO-SERVER Erlang FCFS queue.
##
## Erlang.fitMeanAndOrder(0.5, 2) is Erlang(2/0.5, 2).
k <- 2
model  <- Network$new(paste0("M/Erl/", k))
source <- Source$new(model, "mySource")
queue  <- Queue$new(model, "myQueue", SchedStrategy$FCFS)
sink   <- Sink$new(model, "mySink")

cls <- OpenClass$new(model, "myClass")
source$set_arrival(cls, Exp(1))
queue$set_service(cls, Erlang(2 / 0.5, 2))
queue$set_number_of_servers(k)

model$link(serial_routing(source, queue, sink))
model
