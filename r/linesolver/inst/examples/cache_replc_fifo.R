## cache_replc_fifo -- the R twin of
## matlab/examples/basic/cacheModel/cache_replc_fifo.m: one closed job alternates
## between a Delay and a FIFO CACHE of 5 items and capacity 2, requesting the
## items uniformly (DiscreteSampler(ones(1,n)/n)). A hit and a miss leave as
## HitClass and MissClass, and both switch back to JobClass on the way to the
## Delay.
n <- 5
m <- 2
model <- Network$new("model")
delay <- Delay$new(model, "Delay")
cache <- Cache$new(model, "Cache", n, m, ReplacementStrategy$FIFO)

job  <- ClosedClass$new(model, "JobClass", 1, delay, 0)
hit  <- ClosedClass$new(model, "HitClass", 0, delay, 0)
miss <- ClosedClass$new(model, "MissClass", 0, delay, 0)
delay$set_service(job, Exp(1))
cache$set_read(job, DiscreteSampler(rep(1 / n, n)))
cache$set_hit_class(job, hit)
cache$set_miss_class(job, miss)

P <- model$init_routing_matrix()
P$set(job, job, delay, cache, 1.0)
P$set(hit, job, cache, delay, 1.0)
P$set(miss, job, cache, delay, 1.0)
model$link(P)
model

## The reference prints getAvgNodeTable (the Cache and the hidden CS_* rows), and
## its fluid row is FLD(model, 'method', 'rmf').
golden_view <- "node"
solver_options <- list(FLD = list(method = "rmf"))
