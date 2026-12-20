## tut01: M/M/1 basics
## The R twin of python/examples/gettingstarted/tut01_mm1_basics.py
library(linesolver)

## Block 1: nodes
model  <- Network$new("M/M/1")
source <- Source$new(model, "Source")
queue  <- Queue$new(model, "Queue", SchedStrategy$FCFS)
sink   <- Sink$new(model, "Sink")

## Block 2: classes
jobclass <- OpenClass$new(model, "Class1")
source$set_arrival(jobclass, Exp(1))
queue$set_service(jobclass, Exp(2))

## Block 3: topology
model$link(serial_routing(source, queue, sink))

## Block 4: the model as the portable line-model document
cat(save_model(model))
