## cqn_threeclass_hyperl -- the R twin of
## matlab/examples/basic/closedQN/cqn_threeclass_hyperl.m: the two-class model
## of cqn_twoclass_hyperl with a TWO-SERVER PS queue, Class2 declared with ZERO
## jobs (it is populated only by switching from Class1), and a third,
## independent class cycling Delay <-> Queue1 (circul(2)).
model <- Network$new("model")
delay <- Delay$new(model, "Delay")
queue <- Queue$new(model, "Queue1", SchedStrategy$PS)
queue$set_number_of_servers(2)

c1 <- ClosedClass$new(model, "Class1", 2, delay, 0)
c2 <- ClosedClass$new(model, "Class2", 0, delay, 0)
c3 <- ClosedClass$new(model, "Class3", 1, delay, 0)
delay$set_service(c1, Erlang(3, 2))
delay$set_service(c2, HyperExp(c(0.5, 0.5), c(3.0, 10.0)))
delay$set_service(c3, Exp(1))
queue$set_service(c1, HyperExp(c(0.1, 0.9), c(1.0, 10.0)))
queue$set_service(c2, Exp(2))
queue$set_service(c3, Exp(3))

P <- model$init_routing_matrix()
## P{1,1} = [0.3,0.1; 0.2,0]
P$set(c1, c1, delay, delay, 0.3)
P$set(c1, c1, delay, queue, 0.1)
P$set(c1, c1, queue, delay, 0.2)
## P{1,2} = [0.6,0; 0.8,0]
P$set(c1, c2, delay, delay, 0.6)
P$set(c1, c2, queue, delay, 0.8)
## P{2,1} = [0,0; 1,0]
P$set(c2, c1, queue, delay, 1)
## P{2,2} = [0,1; 0,0]
P$set(c2, c2, delay, queue, 1)
## P{3,3} = circul(2)
P$set(c3, c3, delay, queue, 1)
P$set(c3, c3, queue, delay, 1)
model$link(P)
model
