## ld_multiserver_ps_twoclasses -- the R twin of
## matlab/examples/advanced/loadDependent/ld_multiserver_ps_twoclasses.m: two
## closed classes (4 and 2 jobs) over a Delay and one 2-server PS queue. The
## reference builds this MULTISERVER model and then a load-dependent copy of it;
## the golden is the FIRST MVA table it prints, msT = MVA(model, 'exact') on
## the multiserver model, which is the model built here.
## Exp.fitMean(m) is Exp(1/m); serialRouting(node) is Delay -> Queue1 -> Delay
## for each class.
model <- Network$new("model")
N <- 4
c <- 2
delay <- Delay$new(model, "Delay")
q1    <- Queue$new(model, "Queue1", SchedStrategy$PS)
c1 <- ClosedClass$new(model, "Class1", N, delay, 0)
c2 <- ClosedClass$new(model, "Class2", N / 2, delay, 0)
delay$set_service(c1, Exp(1 / 1.0))
delay$set_service(c2, Exp(1 / 2.0))
q1$set_service(c1, Exp(1 / 1.5))
q1$set_service(c2, Exp(1 / 2.5))
q1$set_number_of_servers(c)

P <- model$init_routing_matrix()
for (cls in list(c1, c2)) {
  P$set(cls, cls, delay, q1, 1)
  P$set(cls, cls, q1, delay, 1)
}
model$link(P)
model

solver_options <- list(MVA = list(method = "exact"))
