## cqn_lcfs_multiclass -- the R twin of
## matlab/examples/basic/closedQN/cqn_lcfs_multiclass.m: three closed classes of
## one job each between an LCFS queue and an LCFS-PR queue.
mu <- 1 / rbind(c(1, 3, 5), c(2, 4, 6))   # 2 stations x 3 classes, rates
R <- ncol(mu)

model <- Network$new("LCFS Multiclass Model")
q1 <- Queue$new(model, "Queue1", SchedStrategy$LCFS)
q2 <- Queue$new(model, "Queue2", SchedStrategy$LCFSPR)

classes <- lapply(seq_len(R), function(r)
  ClosedClass$new(model, sprintf("Class%d", r), 1, q1, 0))
for (r in seq_len(R)) {
  q1$set_service(classes[[r]], Exp(mu[1, r]))
  q2$set_service(classes[[r]], Exp(mu[2, r]))
}

P <- model$init_routing_matrix()
for (r in seq_len(R)) {
  P$set(classes[[r]], q1, q2, 1)
  P$set(classes[[r]], q2, q1, 1)
}
model$link(P)
model
