## test_gallery_merl1_reentrant -- the R twin of gallery_merl1_reentrant(): Erlang service, and a Class1
## job re-enters the FCFS queue as Class2 (a class switch in the routing matrix).
## Erlang.fitMeanAndOrder(1/2, 5) is Erlang(5/(1/2), 5).
model  <- Network$new("M/Erl/1-Reentrant")
source <- Source$new(model, "Source")
queue  <- Queue$new(model, "Queue", SchedStrategy$FCFS)
sink   <- Sink$new(model, "Sink")

c1 <- OpenClass$new(model, "Class1")
c2 <- OpenClass$new(model, "Class2")
source$set_arrival(c1, Exp(1))
source$set_arrival(c2, Disabled())
queue$set_service(c1, Erlang(5 / (1 / 2), 5))
queue$set_service(c2, Exp(3))

P <- model$init_routing_matrix()
P$set(c1, c1, source, queue, 1)
P$set(c1, c2, queue, queue, 1)
P$set(c2, c2, queue, sink, 1)
model$link(P)
model
