## test_gallery_parm1 -- the R twin of gallery_parm1(): PARETO interarrival
## times into an exponential FCFS server.
##
## Pareto.fitMeanAndSCV(1, 64) is spelled out with the reference's formulas:
## shape = 1 + sqrt(1 + 1/SCV), scale = MEAN*(shape - 1)/shape.
MEAN <- 1
SCV  <- 64
shape <- 1 + sqrt(1 + 1 / SCV)
scale <- MEAN * (shape - 1) / shape

model  <- Network$new("Par/M/1")
source <- Source$new(model, "Source")
queue  <- Queue$new(model, "Queue", SchedStrategy$FCFS)
sink   <- Sink$new(model, "Sink")

cls <- OpenClass$new(model, "Class1")
source$set_arrival(cls, Pareto(shape, scale))
queue$set_service(cls, Exp(2))

P <- model$init_routing_matrix()
P$set(cls, source, queue, 1)
P$set(cls, queue, sink, 1)
model$link(P)
model
