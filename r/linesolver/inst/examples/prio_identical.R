## prio_identical -- the R twin of matlab/examples/basic/prioModel/prio_identical.m:
## four closed classes at a GPSPRIO queue, with priorities 0, 1, 1, 2 (Class2 and
## Class3 share a level) and GPS weights 12, 3, 5, 1. The reference passes each
## weight as the third argument of setService; R sets it with set_sched_param,
## the same `schedParams` entry of the document.
model <- Network$new("model")
delay <- Delay$new(model, "Delay")
queue <- Queue$new(model, "Queue1", SchedStrategy$GPSPRIO)

c1 <- ClosedClass$new(model, "Class1", 6, delay, 0)
c2 <- ClosedClass$new(model, "Class2", 4, delay, 1)
c3 <- ClosedClass$new(model, "Class3", 4, delay, 1)
c4 <- ClosedClass$new(model, "Class4", 1, delay, 2)
delay$set_service(c1, Erlang(3.0, 2))
delay$set_service(c2, Exp(1.0))
delay$set_service(c3, Exp(1.0))
delay$set_service(c4, Exp(2.0))
queue$set_service(c1, Exp(30)); queue$set_sched_param(c1, 12)
queue$set_service(c2, Exp(2));  queue$set_sched_param(c2, 3)
queue$set_service(c3, Exp(12)); queue$set_sched_param(c3, 5)
queue$set_service(c4, Exp(1));  queue$set_sched_param(c4, 1)

P <- model$init_routing_matrix()
for (cls in list(c1, c2, c3, c4)) {
  P$set(cls, delay, queue, 1)
  P$set(cls, queue, delay, 1)
}
model$link(P)
model
