## test_gallery_mdk -- the R twin of gallery_mdk() with its default k = 2:
## deterministic service on a two-server FCFS queue.
##
## Exp.fitMean(1) is Exp(1/1) and Det(2/k) is Det(1): the reference declares the
## arrival as a MEAN and the service as the constant itself.
k <- 2
model  <- Network$new("M/D/k")
source <- Source$new(model, "mySource")
queue  <- Queue$new(model, "myQueue", SchedStrategy$FCFS)
sink   <- Sink$new(model, "mySink")

cls <- OpenClass$new(model, "myClass")
source$set_arrival(cls, Exp(1 / 1))
queue$set_service(cls, Det(2 / k))
queue$set_number_of_servers(k)

model$link(serial_routing(source, queue, sink))
model
