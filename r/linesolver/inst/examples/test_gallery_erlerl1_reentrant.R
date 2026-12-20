## test_gallery_erlerl1_reentrant -- the R twin of gallery_erlerl1_reentrant(): Erlang arrivals and
## service, and a Class1 job re-enters the FCFS queue as Class2.
## Erlang.fitMeanAndOrder(m, n) is Erlang(n/m, n), with the reference's n = 5.
n <- 5
model  <- Network$new("Erl/Erl/1-Reentrant")
source <- Source$new(model, "Source")
queue  <- Queue$new(model, "Queue", SchedStrategy$FCFS)
sink   <- Sink$new(model, "Sink")

c1 <- OpenClass$new(model, "Class1")
c2 <- OpenClass$new(model, "Class2")
source$set_arrival(c1, Erlang(n / 1, n))
source$set_arrival(c2, Disabled())
queue$set_service(c1, Erlang(n / 0.1, n))
queue$set_service(c2, Exp(10))

P <- model$init_routing_matrix()
P$set(c1, c1, source, queue, 1)
P$set(c1, c2, queue, queue, 1)
P$set(c2, c2, queue, sink, 1)
model$link(P)
model
