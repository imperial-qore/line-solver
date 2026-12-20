## test_gallery_mm1_prio -- the R twin of gallery_mm1_prio(): two open classes
## at a head-of-line PRIORITY queue. myClass1 is declared with priority 1 and
## myClass2 with 0, and in LINE a SMALLER number is the HIGHER priority.
model  <- Network$new("M[2]/M[2]/1")
source <- Source$new(model, "mySource")
queue  <- Queue$new(model, "myQueue", SchedStrategy$HOL)
sink   <- Sink$new(model, "mySink")

c1 <- OpenClass$new(model, "myClass1", 1)
source$set_arrival(c1, Exp(1))
queue$set_service(c1, Exp(4))
c2 <- OpenClass$new(model, "myClass2", 0)
source$set_arrival(c2, Exp(0.5))
queue$set_service(c2, Exp(4))

model$link(serial_routing(source, queue, sink))
model
