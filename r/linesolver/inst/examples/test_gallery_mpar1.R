## test_gallery_mpar1 -- the R twin of gallery_mpar1(): PARETO service.
##
## Pareto.fitMeanAndSCV(0.5, 64) is spelled out with the reference's formulas:
## shape = 1 + sqrt(1 + 1/SCV), scale = MEAN*(shape - 1)/shape.
MEAN <- 0.5
SCV  <- 64
shape <- 1 + sqrt(1 + 1 / SCV)
scale <- MEAN * (shape - 1) / shape

model  <- Network$new("M/Par/1")
source <- Source$new(model, "Source")
queue  <- Queue$new(model, "Queue", SchedStrategy$FCFS)
sink   <- Sink$new(model, "Sink")

cls <- OpenClass$new(model, "Class1")
source$set_arrival(cls, Exp(1))
queue$set_service(cls, Pareto(shape, scale))

P <- model$init_routing_matrix()
P$set(cls, source, queue, 1)
P$set(cls, queue, sink, 1)
model$link(P)
model
