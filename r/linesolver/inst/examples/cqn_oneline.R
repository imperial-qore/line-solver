## cqn_oneline -- the R twin of matlab/examples/basic/closedQN/cqn_oneline.m.
##
## The reference builds it in one line with Network.cyclicPsInf(N, D, Z), which
## R does not carry, so the network that constructor produces is spelled out:
## one Delay per row of Z (named Delay1, Delay2), then one PS queue per row of D
## (Queue1, Queue2), every class referenced at Delay1 and visiting the stations
## cyclically in that order. Service times are MEANS: D(i,r) and Z(i,r) are the
## mean demands, so the rate is their reciprocal.
D <- rbind(c(10, 5), c(5, 9))
N <- c(1, 2)
Z <- rbind(c(91, 92), c(93, 94))

model <- Network$new("Model")
delays <- lapply(seq_len(nrow(Z)), function(i) Delay$new(model, paste0("Delay", i)))
queues <- lapply(seq_len(nrow(D)), function(i)
  Queue$new(model, paste0("Queue", i), SchedStrategy$PS))
stations <- c(delays, queues)

classes <- lapply(seq_along(N), function(r)
  ClosedClass$new(model, paste0("Class", r), N[r], delays[[1]], 0))
for (r in seq_along(N)) {
  for (i in seq_len(nrow(Z))) delays[[i]]$set_service(classes[[r]], Exp(1 / Z[i, r]))
  for (i in seq_len(nrow(D))) queues[[i]]$set_service(classes[[r]], Exp(1 / D[i, r]))
}

model$link(serial_routing(stations))
model
