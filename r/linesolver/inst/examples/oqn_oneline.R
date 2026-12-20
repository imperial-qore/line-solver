## oqn_oneline -- the R twin of matlab/examples/basic/openQN/oqn_oneline.m.
##
## The reference builds it with Network.tandemPsInf(lambda, D, Z), which R does
## not carry, so the network that constructor produces is spelled out: a
## Source, one Delay per row of Z (Station1), then one PS queue per row of D
## (Station2, Station3) and a Sink, each open class visiting them in that order.
## D and Z are MEAN demands, so the rates are their reciprocals.
lambda <- c(1, 2) / 50
D <- rbind(c(10, 5), c(5, 9))
Z <- rbind(c(91, 92))

model  <- Network$new("Model")
source <- Source$new(model, "Source")
nz <- nrow(Z); nd <- nrow(D)
stations <- c(
  lapply(seq_len(nz), function(i) Delay$new(model, paste0("Station", i))),
  lapply(seq_len(nd), function(i)
    Queue$new(model, paste0("Station", nz + i), SchedStrategy$PS)))
sink <- Sink$new(model, "Sink")

for (r in seq_along(lambda)) {
  cls <- OpenClass$new(model, paste0("Class", r))
  source$set_arrival(cls, Exp(lambda[r]))
  for (i in seq_len(nz)) stations[[i]]$set_service(cls, Exp(1 / Z[i, r]))
  for (i in seq_len(nd)) stations[[nz + i]]$set_service(cls, Exp(1 / D[i, r]))
}

model$link(serial_routing(c(list(source), stations, list(sink))))
model
