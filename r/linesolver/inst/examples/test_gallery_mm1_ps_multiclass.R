## test_gallery_mm1_ps_multiclass -- the multiclass queue under PS.
model  <- Network$new("M[2]/M[2]/1-PS")
source <- Source$new(model, "mySource")
queue  <- Queue$new(model, "myQueue", SchedStrategy$PS)
sink   <- Sink$new(model, "mySink")

c1 <- OpenClass$new(model, "myClass1")
c2 <- OpenClass$new(model, "myClass2")
source$set_arrival(c1, Exp(1.0))
source$set_arrival(c2, Exp(0.5))
queue$set_service(c1, Exp(4.0))
queue$set_service(c2, Exp(4.0))

model$link(serial_routing(source, queue, sink))
model
