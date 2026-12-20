## tut05_completes_flag -- the R twin of
## matlab/examples/gettingstarted/tut05_completes_flag.m: one job cycles through
## three classes at a single FCFS queue (Class1 -> Class2 -> Class3 -> Class1),
## each class an Erlang of order 2 with mean k. The golden is the FIRST NC table
## the reference prints, which is taken before the `completes` flags change, so
## the model here is the one built before that point.
## Erlang.fitMeanAndOrder(m, n) is Erlang(n/m, n).
model <- Network$new("RL")
queue <- Queue$new(model, "Queue", SchedStrategy$FCFS)
K <- 3
N <- c(1, 0, 0)
cl <- lapply(1:K, function(k) {
  c <- ClosedClass$new(model, paste0("Class", k), N[k], queue, 0)
  queue$set_service(c, Erlang(2 / k, 2))
  c
})

P <- model$init_routing_matrix()
P$set(cl[[1]], cl[[2]], queue, queue, 1.0)
P$set(cl[[2]], cl[[3]], queue, queue, 1.0)
P$set(cl[[3]], cl[[1]], queue, queue, 1.0)
model$link(P)
model
