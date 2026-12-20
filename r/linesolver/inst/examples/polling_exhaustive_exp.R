## polling_exhaustive_exp -- the R twin of
## matlab/examples/advanced/cyclicPolling/polling_exhaustive_exp.m: two open classes at
## a cyclic POLLING server with EXHAUSTIVE service and no switchover times. The
## model name is the reference's, which says Gated.
model  <- Network$new("M[2]/M[2]/1-Gated")
source <- Source$new(model, "mySource")
queue  <- Queue$new(model, "myQueue", SchedStrategy$POLLING)
sink   <- Sink$new(model, "mySink")

c1 <- OpenClass$new(model, "myClass1")
source$set_arrival(c1, Exp(0.1))
queue$set_service(c1, Exp(1.0))
c2 <- OpenClass$new(model, "myClass2")
source$set_arrival(c2, Exp(0.1))
queue$set_service(c2, Exp(1.5))
queue$set_polling_type("EXHAUSTIVE")

P <- model$init_routing_matrix()
for (cls in list(c1, c2)) {
  P$set(cls, source, queue, 1)
  P$set(cls, queue, sink, 1)
}
model$link(P)
model
