## polling_exhaustive_det -- the R twin of
## matlab/examples/advanced/cyclicPolling/polling_exhaustive_det.m: two open classes with
## DETERMINISTIC arrivals and service at an EXHAUSTIVE polling server with
## Immediate switchovers. Det.fitMean(m) is Det(m).
model  <- Network$new("M[2]/M[2]/1-Gated")
source <- Source$new(model, "mySource")
queue  <- Queue$new(model, "myQueue", SchedStrategy$POLLING)
sink   <- Sink$new(model, "mySink")

c1 <- OpenClass$new(model, "myClass1")
source$set_arrival(c1, Det(1.0))
queue$set_service(c1, Det(0.001))
c2 <- OpenClass$new(model, "myClass2")
source$set_arrival(c2, Det(1.0))
queue$set_service(c2, Det(0.001))
queue$set_polling_type("EXHAUSTIVE")
queue$set_switchover(c2, dist = Immediate())
queue$set_switchover(c1, dist = Immediate())
P <- model$init_routing_matrix()
for (cls in list(c1, c2)) {
  P$set(cls, source, queue, 1)
  P$set(cls, queue, sink, 1)
}
model$link(P)
model
