## cache_replc_routing -- the R twin of
## matlab/examples/basic/cacheModel/cache_replc_routing.m (its SECOND, correct
## model): open requests (Poisson(2)) read a FIFO cache of 5 items and capacity
## 2, uniformly; hits and misses both go to a Router that sends them at RANDOM
## to two Delays with class-specific service, and then to the Sink.
## RoutingStrategy.RAND over the Router's two links is the 0.5 / 0.5 rows of the
## routing matrix, which is what the reference resolves it to.
model  <- Network$new("model")
n <- 5
m <- 2
source <- Source$new(model, "Source")
cache  <- Cache$new(model, "Cache", n, m, ReplacementStrategy$FIFO)
router <- Router$new(model, "Router")
delay1 <- Delay$new(model, "Delay1")
delay2 <- Delay$new(model, "Delay2")
sink   <- Sink$new(model, "Sink")

job  <- OpenClass$new(model, "InitClass", 0)
hit  <- OpenClass$new(model, "HitClass", 0)
miss <- OpenClass$new(model, "MissClass", 0)
source$set_arrival(job, Exp(2))
delay1$set_service(hit, Exp(10))
delay1$set_service(miss, Exp(1))
delay2$set_service(hit, Exp(20))
delay2$set_service(miss, Exp(2))
cache$set_read(job, DiscreteSampler(rep(1 / n, n)))
cache$set_hit_class(job, hit)
cache$set_miss_class(job, miss)

P <- model$init_routing_matrix()
P$set(job, job, source, cache, 1.0)
for (cls in list(hit, miss)) {
  P$set(cls, cls, cache, router, 1.0)
  P$set(cls, cls, router, delay1, 0.5)
  P$set(cls, cls, router, delay2, 0.5)
  P$set(cls, cls, delay1, sink, 1.0)
  P$set(cls, cls, delay2, sink, 1.0)
}
model$link(P)
model

## The reference prints getAvgNodeTable; its fluid row is FLD(model, 'method',
## 'rmf').
golden_view <- "node"
solver_options <- list(FLD = list(method = "rmf"))
