## mqn_multiserver_ps -- the R twin of
## matlab/examples/basic/mixedQN/mqn_multiserver_ps.m: five PS queues with 1 to 5
## servers, a closed class of three jobs cycling Queue1..Queue4 and an open class
## Source -> Queue1 -> Queue2 -> Queue3 -> Queue5 -> Sink. Queue i serves the
## closed class at rate i and the open class at rate sqrt(i).
model <- Network$new("model")
q <- lapply(1:5, function(i) {
  n <- Queue$new(model, paste0("Queue", i), SchedStrategy$PS)
  n$set_number_of_servers(i)
  n
})
source <- Source$new(model, "Source")
sink   <- Sink$new(model, "Sink")

cc <- ClosedClass$new(model, "ClosedClass", 3, q[[1]], 0)
oc <- OpenClass$new(model, "OpenClass", 0)
for (i in 1:5) {
  q[[i]]$set_service(cc, Exp(i))
  q[[i]]$set_service(oc, Exp(sqrt(i)))
}
source$set_arrival(oc, Exp(0.3))

P <- model$init_routing_matrix()
## Network.serialRouting(Queue1, ..., Queue4) closes the cycle Queue4 -> Queue1.
for (i in 1:3) P$set(cc, q[[i]], q[[i + 1]], 1)
P$set(cc, q[[4]], q[[1]], 1)
## serialRouting(source, Queue1, Queue2, Queue3, Queue5, sink)
P$set(oc, source, q[[1]], 1)
P$set(oc, q[[1]], q[[2]], 1)
P$set(oc, q[[2]], q[[3]], 1)
P$set(oc, q[[3]], q[[5]], 1)
P$set(oc, q[[5]], sink, 1)
model$link(P)
model

## The reference solves CTMC(model, 'exact', options) with options.cutoff = 3,
## and MVA(model, 'exact').
solver_options <- list(CTMC = list(method = "exact", cutoff = 3),
                       MVA  = list(method = "exact"))
