## cqn_twoqueues_multi -- the R twin of
## matlab/examples/basic/closedQN/cqn_twoqueues_multi.m: two closed classes of
## ten jobs each cycling Delay -> Queue1 -> Queue2. Service is declared as MEANS
## (Exp.fitMean), so the rates are reciprocals.
model <- Network$new("model")
delay <- Delay$new(model, "Delay")
q1 <- Queue$new(model, "Queue1", SchedStrategy$FCFS)
q2 <- Queue$new(model, "Queue2", SchedStrategy$FCFS)

c1 <- ClosedClass$new(model, "Class1", 10, delay, 0)
c2 <- ClosedClass$new(model, "Class2", 10, delay, 0)
for (cls in list(c1, c2)) {
  delay$set_service(cls, Exp(1 / 1.0))
  q1$set_service(cls, Exp(1 / 1.5))
  q2$set_service(cls, Exp(1 / 3.0))
}

model$link(serial_routing(delay, q1, q2))
model
