## test_gallery_mm1_tandem_multiclass -- two classes over two queues, with
## per-class service at each. The Source is spelled `Source` here and `mySource`
## in the single-class twin; that is the reference's own inconsistency and the
## golden is keyed by it, so it is copied rather than tidied.
model  <- Network$new("M[2]/M[2]/1 -> -/M[2]/1")
source <- Source$new(model, "Source")
q1     <- Queue$new(model, "Queue1", SchedStrategy$FCFS)
q2     <- Queue$new(model, "Queue2", SchedStrategy$FCFS)
sink   <- Sink$new(model, "mySink")

c1 <- OpenClass$new(model, "myClass1")
c2 <- OpenClass$new(model, "myClass2")
source$set_arrival(c1, Exp(1.0))
source$set_arrival(c2, Exp(0.5))
q1$set_service(c1, Exp(4.0))
q1$set_service(c2, Exp(2.0))
q2$set_service(c1, Exp(6.0))
q2$set_service(c2, Exp(6.0))

model$link(serial_routing(source, q1, q2, sink))
model
