## prio_hol_open -- the R twin of matlab/examples/basic/prioModel/prio_hol_open.m:
## the four-queue open network of oqn_fourqueues with a FCFS front queue and
## SIRO, PS and HOL storage queues. Class2 has priority 1, the others 0 (a
## smaller number is the higher priority). Exp.fitMean(m) is Exp(1/m).
model <- Network$new("MyNetwork")
source <- Source$new(model, "Source")
web <- Queue$new(model, "WebServer", SchedStrategy$FCFS)
s1  <- Queue$new(model, "Storage1", SchedStrategy$SIRO)
s2  <- Queue$new(model, "Storage2", SchedStrategy$PS)
s3  <- Queue$new(model, "Storage3", SchedStrategy$HOL)
sink <- Sink$new(model, "Sink")

prio <- c(0, 1, 0)
classes <- lapply(1:3, function(r) OpenClass$new(model, paste0("Class", r), prio[r]))
svc <- list(web = c(0.3, 0.5, 0.6), s1 = c(1.1, 1.3, 1.5),
            s2 = c(2.0, 2.1, 1.9), s3 = c(2.5, 1.9, 4.3))
st <- list(web = web, s1 = s1, s2 = s2, s3 = s3)

P <- model$init_routing_matrix()
for (r in 1:3) {
  cls <- classes[[r]]
  source$set_arrival(cls, Exp(1 / 10.0))
  for (k in names(st)) st[[k]]$set_service(cls, Exp(1 / svc[[k]][r]))
  P$set(cls, source, web, 1)
  P$set(cls, web, s1, 0.25)
  P$set(cls, web, s2, 0.25)
  P$set(cls, web, s3, 0.25)
  P$set(cls, web, sink, 0.25)
  P$set(cls, s1, web, 1)
  P$set(cls, s2, web, 1)
  P$set(cls, s3, web, 1)
}
model$link(P)
model

## The reference solves CTMC(model, 'exact', ctmcoptions) with ctmcoptions.cutoff = 1.
solver_options <- list(CTMC = list(method = "exact", cutoff = 1))
