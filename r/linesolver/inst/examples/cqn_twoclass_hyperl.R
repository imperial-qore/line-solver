## cqn_twoclass_hyperl -- the R twin of
## matlab/examples/basic/closedQN/cqn_twoclass_hyperl.m: two closed classes
## over a Delay and a PS queue with Erlang and hyperexponential service, and a
## routing matrix that switches Class1 to Class2 (P{1,2}) and back (P{2,1}).
## HyperExp(p, mu1, mu2) is probability p on rate mu1, else rate mu2.
model <- Network$new("model")
delay <- Delay$new(model, "Delay")
queue <- Queue$new(model, "Queue1", SchedStrategy$PS)

c1 <- ClosedClass$new(model, "Class1", 2, delay, 0)
c2 <- ClosedClass$new(model, "Class2", 2, delay, 0)
delay$set_service(c1, Erlang(3, 2))
delay$set_service(c2, HyperExp(c(0.5, 0.5), c(3.0, 10.0)))
queue$set_service(c1, HyperExp(c(0.1, 0.9), c(1.0, 10.0)))
queue$set_service(c2, Exp(1))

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
model$link(P)
model
