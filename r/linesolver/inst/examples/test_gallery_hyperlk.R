## test_gallery_hyperlk -- the R twin of gallery_hyperlk() with its default
## k = 2: hyperexponential arrivals into a two-server Erlang FCFS queue.
##
## R fits nothing (see distributions.R), so the two fits of the reference are
## spelled out here with the reference's own formulas and operation order:
##   HyperExp.fitMeanAndSCVBalanced(1/1.8, 4), balanced means p/mu1 = (1-p)/mu2;
##   Erlang.fitMeanAndSCV(1, 0.25) = Erlang(ceil(1/0.25)/1, ceil(1/0.25)).
MEAN <- 1 / 1.8
SCV  <- 4
mu1 <- -(2 * (((SCV - 1) / (SCV + 1))^(1 / 2) / 2 - 1 / 2)) / MEAN
p   <- 1 / 2 - ((SCV - 1) / (SCV + 1))^(1 / 2) / 2
if (mu1 < 0 || p < 0 || p > 1) {
  p   <- ((SCV - 1) / (SCV + 1))^(1 / 2) / 2 + 1 / 2
  mu1 <- (2 * (((SCV - 1) / (SCV + 1))^(1 / 2) / 2 + 1 / 2)) / MEAN
}
mu2 <- (1 - p) / p * mu1
r <- ceiling(1 / 0.25)

model  <- Network$new("Hyper/Erl/k")
source <- Source$new(model, "mySource")
queue  <- Queue$new(model, "myQueue", SchedStrategy$FCFS)
sink   <- Sink$new(model, "mySink")

cls <- OpenClass$new(model, "myClass")
source$set_arrival(cls, HyperExp(c(p, 1 - p), c(mu1, mu2)))
queue$set_service(cls, Erlang(r / 1, r))
queue$set_number_of_servers(2)

model$link(serial_routing(source, queue, sink))
model
