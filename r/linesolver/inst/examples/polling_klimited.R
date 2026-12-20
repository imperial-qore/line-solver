## polling_klimited -- the R twin of
## matlab/examples/advanced/cyclicPolling/polling_klimited.m: two open classes at a
## cyclic POLLING server with K-LIMITED service (K = 1), an exponential
## switchover after class 1 and an Immediate one after class 2.
model  <- Network$new("M[2]/M[2]/1-Gated")
source <- Source$new(model, "mySource")
queue  <- Queue$new(model, "myQueue", SchedStrategy$POLLING)
sink   <- Sink$new(model, "mySink")

c1 <- OpenClass$new(model, "myClass1")
source$set_arrival(c1, Exp(0.2))
queue$set_service(c1, Exp(1.0))
c2 <- OpenClass$new(model, "myClass2")
source$set_arrival(c2, Exp(0.3))
queue$set_service(c2, Exp(1.5))
queue$set_polling_type("KLIMITED", 1)
queue$set_switchover(c1, dist = Exp(1))
queue$set_switchover(c2, dist = Immediate())
P <- model$init_routing_matrix()
for (cls in list(c1, c2)) {
  P$set(cls, source, queue, 1)
  P$set(cls, queue, sink, 1)
}
model$link(P)
model
