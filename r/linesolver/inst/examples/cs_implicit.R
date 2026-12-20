## cs_implicit -- the R twin of matlab/examples/basic/classSwitching/cs_implicit.m:
## two open classes pass a ClassSwitch NODE before the queue. Its matrix sends
## Class1 to Class1 w.p. 0.3 and to Class2 w.p. 0.7, and Class2 to Class1; the
## routing matrix itself switches nothing. Exp.fitMean(m) is Exp(1/m).
model  <- Network$new("mm1cs")
source <- Source$new(model, "Source 1")
queue  <- Queue$new(model, "Queue 1", SchedStrategy$FCFS)
sink   <- Sink$new(model, "Sink 1")
cs     <- ClassSwitch$new(model, "ClassSwitch 1")

c1 <- OpenClass$new(model, "Class1", 0)
c2 <- OpenClass$new(model, "Class2", 0)
source$set_arrival(c1, Exp(1 / 10.0))
source$set_arrival(c2, Exp(1 / 2.0))
queue$set_service(c1, Exp(1 / 1.0))
queue$set_service(c2, Exp(1 / 1.0))

cs$set_class_switch_matrix(matrix(c(0.3, 0.7,
                                    1.0, 0.0), nrow = 2, byrow = TRUE))

P <- model$init_routing_matrix()
for (cls in list(c1, c2)) {
  P$set(cls, source, cs, 1)
  P$set(cls, cs, queue, 1)
  P$set(cls, queue, sink, 1)
}
model$link(P)
model

## The reference prints getAvgChainTable, and that is what the golden holds.
golden_view <- "chain"
