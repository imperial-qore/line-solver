## cqn_repairmen -- the R twin of matlab/examples/basic/closedQN/cqn_repairmen.m
## and its Python counterpart.
##
## The first CLOSED example here, and the first that needs an explicit routing
## matrix: 30% of repaired machines go on to the repair queue and the rest cycle
## straight back, which serial_routing cannot express.
model <- Network$new("model")
delay <- Delay$new(model, "Delay")
queue <- Queue$new(model, "Queue1", SchedStrategy$FCFS)

## 10 machines, referenced at the Delay, priority 0.
cls <- ClosedClass$new(model, "Class1", 10, delay, 0)

## Exp.fitMean(m) is Exp(1/m): the reference declares MEANS here, not rates.
delay$set_service(cls, Exp(1 / 1.0))
queue$set_service(cls, Exp(1 / 1.5))

P <- model$init_routing_matrix()
P$set(cls, delay, delay, 0.7)
P$set(cls, delay, queue, 0.3)
P$set(cls, queue, delay, 1.0)
model$link(P)
model
