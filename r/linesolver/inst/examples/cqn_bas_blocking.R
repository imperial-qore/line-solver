## cqn_bas_blocking -- the R twin of
## matlab/examples/basic/closedQN/cqn_bas_blocking.m: FINITE CAPACITY with
## blocking-after-service. Queue2 holds one job, and a Queue1 completion that
## finds it full stays blocked on Queue1's server (DropStrategy.BAS, whose wire
## spelling is the DropRule member blockingAfterService).
model <- Network$new("cqn_bas_blocking")
q1 <- Queue$new(model, "Queue1", SchedStrategy$FCFS)
q2 <- Queue$new(model, "Queue2", SchedStrategy$FCFS)

cls <- ClosedClass$new(model, "Class1", 2, q1, 0)
q1$set_service(cls, Exp(1.0))
q2$set_service(cls, Exp(0.8))
q2$set_capacity(1)
q1$set_drop_rule(cls, DropRule$blockingAfterService)

model$link(serial_routing(q1, q2))
model
