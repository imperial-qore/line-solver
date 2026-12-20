## cs_transient_class -- the R twin of
## matlab/examples/basic/classSwitching/cs_transient_class.m: one job over three
## Delays. Class1 at "Queue 0" switches to Class2 or Class3, which then keep
## cycling between "Queue 0" and their own Delay and never return to Class1, so
## Class1 is TRANSIENT. Only the services the reference sets are set.
## Exp.fitMean(m) is Exp(1/m).
model <- Network$new("mm1cs")
n0 <- Delay$new(model, "Queue 0")
n1 <- Delay$new(model, "Queue 1")
n2 <- Delay$new(model, "Queue 2")

c1 <- ClosedClass$new(model, "Class1", 1, n0, 0)
c2 <- ClosedClass$new(model, "Class2", 0, n0, 0)
c3 <- ClosedClass$new(model, "Class3", 0, n0, 0)
n0$set_service(c1, Exp(1 / 1.0))
n0$set_service(c2, Exp(1 / 1.0))
n0$set_service(c3, Exp(1 / 1.0))
n1$set_service(c2, Exp(1 / 1.0))
n2$set_service(c3, Exp(1 / 1.0))

P <- model$init_routing_matrix()
P$set(c1, c1, n0, n0, 0.2)
P$set(c2, c2, n0, n1, 1.0)
P$set(c3, c3, n0, n2, 1.0)
P$set(c1, c2, n0, n1, 0.3)
P$set(c1, c3, n0, n2, 0.5)
P$set(c2, c2, n1, n0, 1)
P$set(c3, c3, n2, n0, 1)
model$link(P)
model

## The reference prints getAvgChainTable, and that is what the golden holds.
golden_view <- "chain"
