## test_gallery_merl1_linear -- the R twin of gallery_merl1_linear() with its
## defaults n = 2, Umax = 0.9: two Erlang queues in series whose orders differ
## (1 and 2), so the same Erlang() constructor is exercised at k = 1 as well.
##
## The means are the reference's: linspace(0.1, Umax, n/2) gives the single
## value Umax when n/2 is 1, mirrored for even n, so both means are 0.9.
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
