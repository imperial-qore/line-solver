## test_gallery_erlerl1 -- the R twin of gallery_erlerl1() with its default
## n = 5: Erlang arrivals into an Erlang FCFS server, plus a second open class
## with no arrivals (Disabled) whose only route is Queue -> Sink. As in the
## reference, Class1 is given no route out of the queue.
##
## Erlang.fitMeanAndOrder(m, n) is Erlang(n/m, n).
n <- 5
model  <- Network$new("Erl/Erl/1")
source <- Source$new(model, "Source")
queue  <- Queue$new(model, "Queue", SchedStrategy$FCFS)
sink   <- Sink$new(model, "Sink")

c1 <- OpenClass$new(model, "Class1")
c2 <- OpenClass$new(model, "Class2")
source$set_arrival(c1, Erlang(n / 1, n))
source$set_arrival(c2, Disabled())
queue$set_service(c1, Erlang(n / 0.5, n))
queue$set_service(c2, Exp(3))

P <- model$init_routing_matrix()
P$set(c1, c1, source, queue, 1)
P$set(c2, c2, queue, sink, 1)
model$link(P)
model
