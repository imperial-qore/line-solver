## cs_single_diamond -- the R twin of
## matlab/examples/basic/classSwitching/cs_single_diamond.m: one job over three
## Delays. From "Queue 0" it stays as Class1 (0.2), or becomes Class2 and visits
## "Queue 1" (0.3), or becomes Class3 and visits "Queue 2" (0.5); both return to
## "Queue 0" as Class1. Classes 2 and 3 start empty. Only the services the
## reference sets are set. Exp.fitMean(m) is Exp(1/m).
model <- Network$new("mm1cs")
n0 <- Delay$new(model, "Queue 0")
n1 <- Delay$new(model, "Queue 1")
n2 <- Delay$new(model, "Queue 2")

c1 <- ClosedClass$new(model, "Class1", 1, n0, 0)
c2 <- ClosedClass$new(model, "Class2", 0, n0, 0)
c3 <- ClosedClass$new(model, "Class3", 0, n0, 0)
n0$set_service(c1, Exp(1 / 1.0))
n1$set_service(c2, Exp(1 / 2.0))
n2$set_service(c3, Exp(1 / 3.0))

P <- model$init_routing_matrix()
P$set(c1, c1, n0, n0, 0.2)
P$set(c1, c2, n0, n1, 0.3)
P$set(c1, c3, n0, n2, 0.5)
P$set(c2, c1, n1, n0, 1)
P$set(c3, c1, n2, n0, 1)
model$link(P)
model

## The reference prints getAvgChainTable, and that is what the golden holds.
golden_view <- "chain"
