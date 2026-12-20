## cqn_bcmp_theorem -- the R twin of
## matlab/examples/basic/closedQN/cqn_bcmp_theorem.m. The reference builds three
## models that differ only in the queue's discipline (PS, FCFS, LCFS-PR) to
## illustrate the BCMP theorem, and its `model` is the PS one, which is what
## the golden records; that model is built here.
c <- 1
model <- Network$new("PS scheduling model")
delay <- Delay$new(model, "Delay")
queue <- Queue$new(model, "Queue1", SchedStrategy$PS)
queue$set_number_of_servers(c)

c1 <- ClosedClass$new(model, "Class1", 2, delay, 0)
c2 <- ClosedClass$new(model, "Class2", 2, delay, 0)
delay$set_service(c1, Erlang(3, 2))
delay$set_service(c2, HyperExp(c(0.5, 0.5), c(3.0, 10.0)))
queue$set_service(c1, Exp(1))
queue$set_service(c2, Exp(1))

P <- model$init_routing_matrix()
for (cls in list(c1, c2)) {
  P$set(cls, delay, queue, 1)
  P$set(cls, queue, delay, 1)
}
model$link(P)
model
