## test_gallery_mhyp1_reentrant -- the R twin of gallery_mhyp1_reentrant(): Coxian service,
## and a Class1 job re-enters the FCFS queue as Class2.
## Coxian.fitMeanAndSCV(0.5, 4), the SCV > 1 branch of the reference:
## mu1 = 2/MEAN, mu2 = mu1/(2*SCV), phi = (1 - mu2/mu1, 1).
model  <- Network$new("M/Hyper/1-Reentrant")
source <- Source$new(model, "Source")
queue  <- Queue$new(model, "Queue", SchedStrategy$FCFS)
sink   <- Sink$new(model, "Sink")

c1 <- OpenClass$new(model, "Class1")
c2 <- OpenClass$new(model, "Class2")
source$set_arrival(c1, Exp(1))
source$set_arrival(c2, Disabled())
queue$set_service(c1, Coxian(c(2 / 0.5, (2 / 0.5) / (2 * 4)), c(1 - ((2 / 0.5) / (2 * 4)) / (2 / 0.5), 1)))
queue$set_service(c2, Exp(3))

P <- model$init_routing_matrix()
P$set(c1, c1, source, queue, 1)
P$set(c1, c2, queue, queue, 1)
P$set(c2, c2, queue, sink, 1)
model$link(P)
model
