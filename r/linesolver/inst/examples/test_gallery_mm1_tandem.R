## test_gallery_mm1_tandem -- two queues in series, the first non-trivial
## topology: serial_routing has three hops to close rather than two.
##
## THE SERVICE IS DECLARED AS A MEAN, NOT A RATE. The gallery builds this as
## gallery_mm1_linear(2, umax = 0.9): each queue is given a service MEAN of 0.9
## against an arrival rate of 1, so the utilisation is 0.9 and the queue length
## is 9. Writing Exp(0.9) here instead of Exp(1/0.9) would be a rate of 0.9 and
## a utilisation of 1.11, which is an unstable model rather than a slightly
## wrong one. (The ldes/mm1_tandem.json fixture in this repository is a
## DIFFERENT model, with service rate 10; it is not this example.)
model  <- Network$new("M/M/1-Linear")
source <- Source$new(model, "mySource")
q1     <- Queue$new(model, "Queue1", SchedStrategy$FCFS)
q2     <- Queue$new(model, "Queue2", SchedStrategy$FCFS)
sink   <- Sink$new(model, "mySink")

cls <- OpenClass$new(model, "myClass")
source$set_arrival(cls, Exp(1.0))
q1$set_service(cls, Exp(1 / 0.9))
q2$set_service(cls, Exp(1 / 0.9))

model$link(serial_routing(source, q1, q2, sink))
model
