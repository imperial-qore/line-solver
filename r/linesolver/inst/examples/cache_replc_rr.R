## cache_replc_rr -- the R twin of
## matlab/examples/basic/cacheModel/cache_replc_rr.m: an OPEN stream of requests
## into a RANDOM-REPLACEMENT cache of 5 items and capacity 2, with Zipf(1.4, 5)
## item popularity. A hit and a miss leave to the Sink as HitClass and
## MissClass.
n <- 5
m <- 2
model  <- Network$new("model")
source <- Source$new(model, "Source")
cache  <- Cache$new(model, "Cache", n, m, ReplacementStrategy$RR)
sink   <- Sink$new(model, "Sink")

job  <- OpenClass$new(model, "InitClass", 0)
hit  <- OpenClass$new(model, "HitClass", 0)
miss <- OpenClass$new(model, "MissClass", 0)
source$set_arrival(job, Exp(2))
cache$set_read(job, Zipf(1.4, n))
cache$set_hit_class(job, hit)
cache$set_miss_class(job, miss)

P <- model$init_routing_matrix()
P$set(job, job, source, cache, 1.0)
P$set(hit, hit, cache, sink, 1.0)
P$set(miss, miss, cache, sink, 1.0)
model$link(P)
model

## The reference prints getAvgNodeTable (the Cache and Sink rows), and its
## fluid row is FLD(model, 'method', 'rmf'). (Its CTMC(model, 'exact', 'cutoff',
## 1) has no golden row, so no option is declared for it.)
golden_view <- "node"
solver_options <- list(FLD = list(method = "rmf"))
