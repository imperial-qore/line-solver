## tut03_repairmen -- the R twin of
## matlab/examples/gettingstarted/tut03_repairmen.m: the machine-repairman
## model, three machines between a working-state Delay and a TWO-SERVER FCFS
## repair queue. ClosedClass(model, name, N, refstat) has priority 0.
model <- Network$new("MRP")
delay <- Delay$new(model, "WorkingState")
queue <- Queue$new(model, "RepairQueue", SchedStrategy$FCFS)
queue$set_number_of_servers(2)

cls <- ClosedClass$new(model, "Machines", 3, delay, 0)
delay$set_service(cls, Exp(0.5))
queue$set_service(cls, Exp(4.0))

model$link(serial_routing(delay, queue))
model
