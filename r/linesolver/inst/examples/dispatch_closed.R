## dispatch_closed -- the R twin of matlab/examples/basic/cluster/dispatch_closed.m.
## R has no Cluster builder, so what Cluster().build() makes through
## MNetwork.clusterClosed is spelled out: a Delay named Think (mean 1.0), a
## Router named Dispatcher, three PS stations of rate 1.0, and ten jobs of one
## closed class. Dispatching is RAND, which over three links is the uniform
## probability 1/3. Exp.fitMean(m) is Exp(1/m).
M <- 3
model <- Network$new("Cluster")
think <- Delay$new(model, "Think")
disp  <- Router$new(model, "Dispatcher")
stations <- lapply(seq_len(M), function(i)
  Queue$new(model, paste0("Station", i), SchedStrategy$PS))

cls <- ClosedClass$new(model, "Class1", 10, think, 0)
think$set_service(cls, Exp(1 / 1.0))
for (st in stations) st$set_service(cls, Exp(1 / (1 / 1.0)))

P <- model$init_routing_matrix()
P$set(cls, think, disp, 1.0)
for (st in stations) {
  P$set(cls, disp, st, 1 / M)
  P$set(cls, st, think, 1.0)
}
model$link(P)
model
