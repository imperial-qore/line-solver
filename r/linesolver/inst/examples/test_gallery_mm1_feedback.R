## test_gallery_mm1_feedback -- the R twin of gallery_mm1_feedback() with its
## default p = 1/3: a SELF-LOOP in the routing matrix, which serial_routing
## cannot express. Arrival and service are declared as MEANS (Exp.fitMean).
p <- 1 / 3
model  <- Network$new("M/M/1-Feedback")
source <- Source$new(model, "Source")
queue  <- Queue$new(model, "Queue", SchedStrategy$FCFS)
sink   <- Sink$new(model, "Sink")

cls <- OpenClass$new(model, "Class1")
source$set_arrival(cls, Exp(1 / 1))
queue$set_service(cls, Exp(1 / 0.5))

P <- model$init_routing_matrix()
P$set(cls, source, queue, 1)
P$set(cls, queue, queue, p)
P$set(cls, queue, sink, 1 - p)
model$link(P)
model
