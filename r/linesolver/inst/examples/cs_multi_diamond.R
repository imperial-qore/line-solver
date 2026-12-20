## cs_multi_diamond -- the R twin of
## matlab/examples/basic/classSwitching/cs_multi_diamond.m: open Class1 jobs
## arrive at "Queue 0" and loop there (0.2), or switch to Class2 and visit
## "Queue 1" (0.3), or switch to Class3 and visit "Queue 2" (0.5), leaving
## from either to the Sink. Classes 2 and 3 have no arrival, and only the
## services the reference sets are set.
model  <- Network$new("mm1cs")
source <- Source$new(model, "Source 1")
q0     <- Queue$new(model, "Queue 0", SchedStrategy$FCFS)
q1     <- Queue$new(model, "Queue 1", SchedStrategy$FCFS)
q2     <- Queue$new(model, "Queue 2", SchedStrategy$FCFS)
sink   <- Sink$new(model, "Sink 1")

c1 <- OpenClass$new(model, "Class1", 0)
c2 <- OpenClass$new(model, "Class2", 0)
c3 <- OpenClass$new(model, "Class3", 0)

source$set_arrival(c1, Exp(1))
q0$set_service(c1, Exp(10))
q1$set_service(c2, Exp(20))
q2$set_service(c3, Exp(30))

P <- model$init_routing_matrix()
P$set(c1, c1, source, q0, 1)
P$set(c1, c1, q0, q0, 0.2)
P$set(c1, c2, q0, q1, 0.3)
P$set(c1, c3, q0, q2, 0.5)
P$set(c2, c2, q1, sink, 1)
P$set(c3, c3, q2, sink, 1)
model$link(P)
model

## The reference prints getAvgChainTable, and that is what the golden holds.
golden_view <- "chain"
