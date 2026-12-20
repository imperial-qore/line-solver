## retrieval_ps -- the R twin of matlab/examples/basic/cacheModel/retrieval_ps.m:
## open requests read an RR cache of 7 items and capacity 6 with access
## probabilities (49, 49, 49, 49, 7, 1, 1) / 205; a miss is fetched through one
## PS retrieval queue (Exp(1)) and returns to the cache before it leaves as a
## MissClass job.
##
## WHAT setRetrievalSystem(jobClass, missClass, queue) BUILDS, spelled out: one
## retrieval class per item, "InitClass_retrievalClass_<k>", whose read is the
## point mass on item k and whose miss class is MissClass; each inherits the read
## class's service at the retrieval queue, holds a class capacity of 1 there, and
## follows the read class's cache -> queue -> cache rows. The retrieval system
## holds n - m = 1 fetch at once.
model  <- Network$new("DelayedHits")
source <- Source$new(model, "Source")
n <- 7
cache  <- Cache$new(model, "Cache", n, 6, ReplacementStrategy$RR)
queue  <- Queue$new(model, "Queue", SchedStrategy$PS)
sink   <- Sink$new(model, "Sink")

job  <- OpenClass$new(model, "InitClass", 0)
hit  <- OpenClass$new(model, "HitClass", 0)
miss <- OpenClass$new(model, "MissClass", 0)
rc <- lapply(1:n, function(k) OpenClass$new(model, paste0("InitClass_retrievalClass_", k), 0))

source$set_arrival(job, Exp(1))
queue$set_service(job, Exp(1.0))
cache$set_read(job, DiscreteSampler(c(49, 49, 49, 49, 7, 1, 1) / 205))
cache$set_hit_class(job, hit)
cache$set_miss_class(job, miss)
for (k in 1:n) {
  e <- rep(0, n); e[k] <- 1
  cache$set_read(rc[[k]], DiscreteSampler(e))
  cache$set_miss_class(rc[[k]], miss)
  queue$set_service(rc[[k]], Exp(1.0))
  queue$set_class_capacity(rc[[k]], 1)
}
items <- stats::setNames(lapply(rc, function(c) c$name), as.character(0:(n - 1)))
cache$set_retrieval(job, queue, items = items, capacity = 1)

P <- model$init_routing_matrix()
P$set(job, job, source, cache, 1.0)
P$set(hit, hit, cache, sink, 1.0)
P$set(miss, miss, cache, sink, 1.0)
for (k in 1:n) {
  P$set(rc[[k]], rc[[k]], source, cache, 1.0)
  P$set(rc[[k]], rc[[k]], cache, queue, 1.0)
  P$set(rc[[k]], rc[[k]], queue, cache, 1.0)
}
model$link(P)
model

## The reference prints getAvgCacheTable, and that is what the golden holds.
golden_view <- "cache"
