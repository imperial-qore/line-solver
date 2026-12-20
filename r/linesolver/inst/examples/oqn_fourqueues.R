## oqn_fourqueues -- the R twin of matlab/examples/basic/openQN/oqn_fourqueues.m:
## three open classes at a FCFS front queue that sends a job to one of three
## storage queues (two FCFS, one PS) with probability 1/4 each, or out with
## probability 1/4; every storage queue returns to the front queue.
## Exp.fitMean(m) is Exp(1/m).
model <- Network$new("MyNetwork")
source <- Source$new(model, "Source")
q1 <- Queue$new(model, "Queue1", SchedStrategy$FCFS)
q2 <- Queue$new(model, "Queue2", SchedStrategy$FCFS)
q3 <- Queue$new(model, "Queue3", SchedStrategy$PS)
q4 <- Queue$new(model, "Queue4", SchedStrategy$FCFS)
sink <- Sink$new(model, "Sink")

classes <- lapply(1:3, function(r) OpenClass$new(model, paste0("Class", r), 0))
arr <- c(5.0, 8.0, 7.0)
svc <- list(q1 = c(0.3, 0.5, 0.6), q2 = c(1.1, 1.3, 1.5),
            q3 = c(2.0, 2.1, 1.9), q4 = c(1.5, 0.9, 2.3))
queues <- list(q1 = q1, q2 = q2, q3 = q3, q4 = q4)

P <- model$init_routing_matrix()
for (r in 1:3) {
  cls <- classes[[r]]
  source$set_arrival(cls, Exp(1 / arr[r]))
  for (q in names(queues)) queues[[q]]$set_service(cls, Exp(1 / svc[[q]][r]))
  P$set(cls, source, q1, 1)
  P$set(cls, q1, q2, 0.25)
  P$set(cls, q1, q3, 0.25)
  P$set(cls, q1, q4, 0.25)
  P$set(cls, q1, sink, 0.25)
  P$set(cls, q2, q1, 1)
  P$set(cls, q3, q1, 1)
  P$set(cls, q4, q1, 1)
}
model$link(P)
model

## The reference solves CTMC(model, 'exact', options) with options.cutoff = 1.
solver_options <- list(CTMC = list(method = "exact", cutoff = 1))
