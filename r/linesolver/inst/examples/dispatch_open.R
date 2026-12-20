## dispatch_open -- the R twin of matlab/examples/basic/cluster/dispatch_open.m:
## the first ROUTER here. The reference's Cluster builder makes a Source, a
## Router named Dispatcher, three PS stations and a Sink, and dispatches
## RANDomly; random dispatch over three links is the uniform probability 1/3,
## which is how the reference document records it.
M <- 3
model  <- Network$new("Cluster")
source <- Source$new(model, "Source")
disp   <- Router$new(model, "Dispatcher")
stations <- lapply(seq_len(M), function(i)
  Queue$new(model, paste0("Station", i), SchedStrategy$PS))
sink <- Sink$new(model, "Sink")

cls <- OpenClass$new(model, "Class1", 0)
source$set_arrival(cls, Exp(0.4))
for (st in stations) st$set_service(cls, Exp(1.0))

P <- model$init_routing_matrix()
P$set(cls, source, disp, 1.0)
for (st in stations) {
  P$set(cls, disp, st, 1 / M)
  P$set(cls, st, sink, 1.0)
}
model$link(P)
model
