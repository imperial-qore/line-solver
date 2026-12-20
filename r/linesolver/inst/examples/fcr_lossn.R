## fcr_lossn -- the R twin of matlab/examples/advanced/fcRegion/fcr_lossn.m: a
## LOSS NETWORK, two open classes (Class2 at priority 1) through one Delay that
## a finite capacity region caps at 5 jobs in all and 3 per class, DROPPING the
## jobs it cannot admit. addRegion names the first region "FCR1"; setDropRule
## (class, true) is the "drop" rule.
model  <- Network$new("FCR Loss Network")
source <- Source$new(model, "Source")
delay  <- Delay$new(model, "Delay")
sink   <- Sink$new(model, "Sink")

class1 <- OpenClass$new(model, "Class1", 0)
class2 <- OpenClass$new(model, "Class2", 1)
source$set_arrival(class1, Exp(0.3))
source$set_arrival(class2, Exp(0.2))
delay$set_service(class1, Exp(1.0))
delay$set_service(class2, Exp(0.8))

P <- model$init_routing_matrix()
P$set(class1, class1, source, delay, 1.0)
P$set(class1, class1, delay, sink, 1.0)
P$set(class2, class2, source, delay, 1.0)
P$set(class2, class2, delay, sink, 1.0)
model$link(P)
model$add_region("FCR1", list(delay), global_max_jobs = 5,
                 class_max_jobs = c(Class1 = 3, Class2 = 3),
                 drop_rule = c(Class1 = "drop", Class2 = "drop"))
model
