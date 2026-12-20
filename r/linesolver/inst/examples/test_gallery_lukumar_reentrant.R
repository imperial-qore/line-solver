## test_gallery_lukumar_reentrant -- the R twin of gallery_lukumar_reentrant()
## with its default FCFS scheduling: the Lu-Kumar reentrant line. Two chains of
## two classes each visit Station1 and Station2 in opposite orders, switching
## class between the visits (Class1 -> Class2 and Class3 -> Class4); a class a
## station never serves is Disabled there. The priorities (1, 0, 1, 0) are
## declared as in the reference even though FCFS does not read them.
model    <- Network$new("Lu-Kumar-Reentrant")
source   <- Source$new(model, "Source")
station1 <- Queue$new(model, "Station1", SchedStrategy$FCFS)
station2 <- Queue$new(model, "Station2", SchedStrategy$FCFS)
sink     <- Sink$new(model, "Sink")

c1 <- OpenClass$new(model, "Class1", 1)
c2 <- OpenClass$new(model, "Class2", 0)
c3 <- OpenClass$new(model, "Class3", 1)
c4 <- OpenClass$new(model, "Class4", 0)

arrival_rate <- 0.08
source$set_arrival(c1, Exp(arrival_rate))
source$set_arrival(c2, Disabled())
source$set_arrival(c3, Exp(arrival_rate))
source$set_arrival(c4, Disabled())

m1 <- 10.0; m2 <- 1.0; m3 <- 10.0; m4 <- 1.0
station1$set_service(c1, Exp(1 / m1))
station1$set_service(c2, Disabled())
station1$set_service(c3, Disabled())
station1$set_service(c4, Exp(1 / m4))
station2$set_service(c1, Disabled())
station2$set_service(c2, Exp(1 / m2))
station2$set_service(c3, Exp(1 / m3))
station2$set_service(c4, Disabled())

P <- model$init_routing_matrix()
P$set(c1, c1, source, station1, 1)
P$set(c1, c2, station1, station2, 1)
P$set(c2, c2, station2, sink, 1)
P$set(c3, c3, source, station2, 1)
P$set(c3, c4, station2, station1, 1)
P$set(c4, c4, station1, sink, 1)
model$link(P)
model
