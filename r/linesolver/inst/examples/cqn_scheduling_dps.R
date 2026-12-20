## cqn_scheduling_dps -- the R twin of
## matlab/examples/basic/closedQN/cqn_scheduling_dps.m: two closed classes over
## a Delay, a PS queue and a DPS queue. The reference passes the DPS weight as
## the third argument of setService; R sets it with set_sched_param, which is
## the same `schedParams` entry of the document. Queue1 is PS and carries the
## weights as well, exactly as the reference declares them.
model <- Network$new("model")
node1 <- Delay$new(model, "Delay")
node2 <- Queue$new(model, "Queue1", SchedStrategy$PS)
node3 <- Queue$new(model, "Queue2", SchedStrategy$DPS)

c1 <- ClosedClass$new(model, "Class1", 2, node1, 0)
c2 <- ClosedClass$new(model, "Class2", 1, node1, 0)

node1$set_service(c1, Exp(3))
node1$set_service(c2, Exp(0.5))
node2$set_service(c1, Exp(0.1)); node2$set_sched_param(c1, 5)
node2$set_service(c2, Exp(1));   node2$set_sched_param(c2, 1)
node3$set_service(c1, Exp(0.1)); node3$set_sched_param(c1, 1)
node3$set_service(c2, Exp(1));   node3$set_sched_param(c2, 5)

P <- model$init_routing_matrix()
P$set(c1, c1, node1, node2, 0.3)
P$set(c1, c1, node1, node3, 0.7)
P$set(c1, c1, node2, node1, 1.0)
P$set(c1, c1, node3, node1, 1.0)
P$set(c2, c2, node1, node2, 0.7)
P$set(c2, c2, node1, node3, 0.3)
P$set(c2, c2, node2, node1, 1.0)
P$set(c2, c2, node3, node1, 1.0)
model$link(P)
model
