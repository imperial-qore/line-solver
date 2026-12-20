## cqn_multiserver -- the R twin of
## matlab/examples/basic/closedQN/cqn_multiserver.m: four closed classes over a
## Delay and two three-server FCFS queues, with Disabled service, an Erlang
## service, and CLASS SWITCHING in the routing matrix (Class1 <-> Class2 and
## Class3 <-> Class4 swap on the way from the Delay to Queue1).
model <- Network$new("model")
delay <- Delay$new(model, "Delay")
q1 <- Queue$new(model, "Queue1", SchedStrategy$FCFS)
q2 <- Queue$new(model, "Queue2", SchedStrategy$FCFS)
q1$set_number_of_servers(3)
q2$set_number_of_servers(3)

c1 <- ClosedClass$new(model, "Class1", 2, delay, 0)
c2 <- ClosedClass$new(model, "Class2", 2, delay, 0)
c3 <- ClosedClass$new(model, "Class3", 2, delay, 0)
c4 <- ClosedClass$new(model, "Class4", 1, delay, 0)

delay$set_service(c1, Exp(1))
delay$set_service(c2, Exp(1))
delay$set_service(c3, Exp(10))
delay$set_service(c4, Exp(1))
q1$set_service(c1, Exp(1))
q1$set_service(c2, Erlang(1, 2))
q1$set_service(c3, Exp(10))
q1$set_service(c4, Exp(1))
q2$set_service(c1, Disabled())
q2$set_service(c2, Disabled())
q2$set_service(c3, Erlang(1, 2))
q2$set_service(c4, Exp(1))

P <- model$init_routing_matrix()
## myP{1,1} and myP{1,2}
P$set(c1, c1, delay, q1, 0.5)
P$set(c1, c1, q1, delay, 1)
P$set(c1, c1, q2, delay, 1)
P$set(c1, c2, delay, q1, 0.5)
## myP{2,2} and myP{2,1}
P$set(c2, c2, q1, delay, 1)
P$set(c2, c2, q2, delay, 1)
P$set(c2, c1, delay, q1, 1)
## myP{3,3} and myP{3,4}
P$set(c3, c3, delay, q1, 0.25)
P$set(c3, c3, delay, q2, 0.25)
P$set(c3, c3, q1, delay, 1)
P$set(c3, c3, q2, delay, 1)
P$set(c3, c4, delay, q1, 0.5)
## myP{4,4} and myP{4,3}
P$set(c4, c4, q1, delay, 1)
P$set(c4, c4, q2, delay, 1)
P$set(c4, c3, delay, q1, 1)
model$link(P)
model
