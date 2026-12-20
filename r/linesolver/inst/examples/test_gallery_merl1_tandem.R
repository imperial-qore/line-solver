## test_gallery_merl1_tandem -- the R twin of gallery_merl1_tandem(), which is
## gallery_merl1_linear(2) with the default Umax = 0.9: two Erlang queues in
## series of orders 1 and 2, both of mean 0.9 (linspace(0.1, 0.9, 1) is the
## single value 0.9, then mirrored).
n <- 2
Umax <- 0.9
means <- if (n / 2 == 1) Umax else seq(0.1, Umax, length.out = n / 2)
means <- c(means, rev(means))

model  <- Network$new("M/Erl/1-Linear")
source <- Source$new(model, "mySource")
queues <- lapply(seq_len(n), function(i)
  Queue$new(model, paste0("Queue", i), SchedStrategy$FCFS))
sink   <- Sink$new(model, "mySink")

cls <- OpenClass$new(model, "myClass")
source$set_arrival(cls, Exp(1))
## Erlang.fitMeanAndOrder(means(i), i) = Erlang(i/means(i), i).
for (i in seq_len(n)) queues[[i]]$set_service(cls, Erlang(i / means[i], i))

model$link(serial_routing(c(list(source), queues, list(sink))))
model
