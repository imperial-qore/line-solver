## test_gallery_mm1_ps_feedback -- the R twin of gallery_mm1_ps_feedback():
## test_gallery_mm1_feedback with the queue under processor sharing.
p <- 1 / 3
model  <- Network$new("M/M/1-PS-Feedback")
source <- Source$new(model, "Source")
queue  <- Queue$new(model, "Queue", SchedStrategy$PS)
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
