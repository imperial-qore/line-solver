## cqn_repairmen_multi -- the R twin of
## matlab/examples/basic/closedQN/cqn_repairmen_multi.m: a two-class
## machine-repairman model, a Delay and a THREE-SERVER FCFS queue, 4 and 2 jobs.
model <- Network$new("model")
delay <- Delay$new(model, "Delay")
queue <- Queue$new(model, "Queue1", SchedStrategy$FCFS)
queue$set_number_of_servers(3)

c1 <- ClosedClass$new(model, "Class1", 4, delay, 0)
c2 <- ClosedClass$new(model, "Class2", 2, delay, 0)
delay$set_service(c1, Exp(1))
delay$set_service(c2, Exp(1))
queue$set_service(c1, Exp(1))
queue$set_service(c2, Exp(10))

## Network.serialRouting(node) over a closed model closes the cycle.
P <- model$init_routing_matrix()
for (cls in list(c1, c2)) {
  P$set(cls, delay, queue, 1)
  P$set(cls, queue, delay, 1)
}
model$link(P)
model

## The golden's MVA row is the FIRST MVA the reference builds, with
## options.config.multiserver = 'softmin'.
solver_options <- list(MVA = list(multiserver = "softmin"))
