## fj_basic_nesting -- the R twin of
## matlab/examples/basic/forkJoin/fj_basic_nesting.m: NESTED forks. class1 forks
## once (Fork1, one task per link) over two PS queues; class2 first passes
## Fork1_1, which sends TWO tasks down its single link into Fork1, and is
## rejoined by Join1 then Join1_1.
model <- Network$new("model")
delay <- Delay$new(model, "Delay")
fork1 <- Fork$new(model, "Fork1")
fork1$set_tasks_per_link(1)
fork11 <- Fork$new(model, "Fork1_1")
fork11$set_tasks_per_link(2)
join1  <- Join$new(model, "Join1", fork1)
join11 <- Join$new(model, "Join1_1", fork11)
q1 <- Queue$new(model, "Queue1", SchedStrategy$PS)
q2 <- Queue$new(model, "Queue2", SchedStrategy$PS)

c1 <- ClosedClass$new(model, "class1", 5, delay, 0)
c2 <- ClosedClass$new(model, "class2", 2, delay, 0)
delay$set_service(c1, Exp(0.25))
q1$set_service(c1, Exp(1.0))
q2$set_service(c1, Exp(0.75))
delay$set_service(c2, Exp(0.25))
q1$set_service(c2, Exp(2.0))
q2$set_service(c2, Exp(2.0))

P <- model$init_routing_matrix()
P$set(c1, delay, fork1, 1.0)
P$set(c1, fork1, q1, 1.0)
P$set(c1, fork1, q2, 1.0)
P$set(c1, q1, join1, 1.0)
P$set(c1, q2, join1, 1.0)
P$set(c1, join1, delay, 1.0)
P$set(c2, delay, fork11, 1.0)
P$set(c2, fork11, fork1, 1.0)
P$set(c2, fork1, q1, 1.0)
P$set(c2, fork1, q2, 1.0)
P$set(c2, q1, join1, 1.0)
P$set(c2, q2, join1, 1.0)
P$set(c2, join1, join11, 1.0)
P$set(c2, join11, delay, 1.0)
model$link(P)
model
