## fj_cs_multi_visits -- the R twin of
## matlab/examples/basic/forkJoin/fj_cs_multi_visits.m: open class1 jobs
## (Poisson(0.1)) fork over two PS queues and join; the Join switches them to
## class2, which forks over the same two queues a SECOND time and then leaves.
## class2 has no arrival of its own.
model  <- Network$new("model")
source <- Source$new(model, "Source")
q1     <- Queue$new(model, "Queue1", SchedStrategy$PS)
q2     <- Queue$new(model, "Queue2", SchedStrategy$PS)
fork   <- Fork$new(model, "Fork")
join   <- Join$new(model, "Join", fork)
sink   <- Sink$new(model, "Sink")

c1 <- OpenClass$new(model, "class1", 0)
c2 <- OpenClass$new(model, "class2", 0)
source$set_arrival(c1, Exp(0.1))
q1$set_service(c1, Exp(1.0))
q2$set_service(c1, Exp(1.0))
q1$set_service(c2, Exp(1.0))
q2$set_service(c2, Exp(1.0))

P <- model$init_routing_matrix()
P$set(c1, c1, source, fork, 1)
P$set(c1, c1, fork, q1, 1.0)
P$set(c1, c1, fork, q2, 1.0)
P$set(c1, c1, q1, join, 1.0)
P$set(c1, c1, q2, join, 1.0)
P$set(c1, c2, join, fork, 1.0)
P$set(c2, c2, fork, q1, 1.0)
P$set(c2, c2, fork, q2, 1.0)
P$set(c2, c2, q1, join, 1.0)
P$set(c2, c2, q2, join, 1.0)
P$set(c2, c2, join, sink, 1.0)
model$link(P)
model
