## cqn_multiserver_nc -- the R twin of
## matlab/examples/basic/closedQN/cqn_multiserver_nc.m: five jobs between a
## Delay of mean 1 and a THREE-SERVER FCFS queue of mean 0.8.
## Exp.fitMean(m) is Exp(1/m).
model <- Network$new("model")
delay <- Delay$new(model, "Delay")
queue <- Queue$new(model, "Queue1", SchedStrategy$FCFS)
queue$set_number_of_servers(3)

cls <- ClosedClass$new(model, "Class1", 5, delay, 0)
delay$set_service(cls, Exp(1 / 1.0))
queue$set_service(cls, Exp(1 / 0.8))

P <- model$init_routing_matrix()
P$set(cls, delay, queue, 1.0)
P$set(cls, queue, delay, 1.0)
model$link(P)
model
