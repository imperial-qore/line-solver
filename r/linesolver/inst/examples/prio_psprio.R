## prio_psprio -- the R twin of matlab/examples/basic/prioModel/prio_psprio.m: two
## closed classes at a PSPRIO queue (processor sharing within the highest
## priority level present), Class1 at priority 0 and Class2 at priority 1.
## HyperExp(p, mu1, mu2) is probability p on rate mu1, else rate mu2.
model <- Network$new("MyNetwork")
delay <- Delay$new(model, "SlowDelay")
queue <- Queue$new(model, "PSPRIOQueue", SchedStrategy$PSPRIO)

c1 <- ClosedClass$new(model, "Class1", 2, delay, 0)
c2 <- ClosedClass$new(model, "Class2", 2, delay, 1)
delay$set_service(c1, Erlang(3, 2))
delay$set_service(c2, HyperExp(c(0.5, 0.5), c(3.0, 10.0)))
queue$set_service(c1, HyperExp(c(0.1, 0.9), c(1.0, 10.0)))
queue$set_service(c2, Exp(1))

P <- model$init_routing_matrix()
for (cls in list(c1, c2)) {
  P$set(cls, delay, queue, 1)
  P$set(cls, queue, delay, 1)
}
model$link(P)
model
