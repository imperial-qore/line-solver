## oqn_cs_routing -- the R twin of matlab/examples/basic/openQN/oqn_cs_routing.m:
## three open classes through two PS queues with a ClassSwitch node between
## them. The node's own matrix is the identity; the switch to Class C is carried
## by the routing matrix entries out of the ClassSwitch node, as in the
## reference. Exp.fitMean(m) is Exp(1/m).
model <- Network$new("myModel")
source <- Source$new(model, "Source 1")
q1     <- Queue$new(model, "Queue 1", SchedStrategy$PS)
cs     <- ClassSwitch$new(model, "ClassSwitch 1")
sink   <- Sink$new(model, "Sink 1")
q2     <- Queue$new(model, "Queue 2", SchedStrategy$PS)

cA <- OpenClass$new(model, "Class A", 0)
cB <- OpenClass$new(model, "Class B", 0)
cC <- OpenClass$new(model, "Class C", 0)

source$set_arrival(cA, Exp(1 / 0.5))
source$set_arrival(cB, Exp(1 / 1.0))
source$set_arrival(cC, Disabled())
q1$set_service(cA, Exp(1 / 0.2))
q1$set_service(cB, Exp(1 / 0.3))
q1$set_service(cC, Exp(1 / 0.333333))
q2$set_service(cA, Exp(1 / 1.0))
q2$set_service(cB, Exp(1 / 1.0))
q2$set_service(cC, Exp(1 / 0.15))

cs$set_class_switch_matrix(diag(3))

P <- model$init_routing_matrix()
P$set(cA, cA, source, q1, 1)
P$set(cA, cA, q1, cs, 1)
P$set(cA, cA, q2, sink, 1)
P$set(cA, cC, cs, q2, 1)
P$set(cB, cB, source, q1, 1)
P$set(cB, cB, q1, cs, 1)
P$set(cB, cB, q2, sink, 1)
P$set(cB, cC, cs, q2, 1)
P$set(cC, cC, source, q1, 1)
P$set(cC, cC, q1, cs, 1)
P$set(cC, cC, cs, q2, 1)
P$set(cC, cC, q2, sink, 1)
model$link(P)
model

## The reference solves CTMC(model, 'exact', options) with the per-(station,class)
## cutoff matrix options.cutoff = [1,1,0;3,3,0;0,0,3].
solver_options <- list(CTMC = list(method = "exact", cutoff = "1,1,0;3,3,0;0,0,3"))
