## test_gallery_mhypk -- the R twin of gallery_mhypk(): with its default k = 2:
## Poisson arrivals into a TWO-SERVER Coxian FCFS queue.
## Coxian.fitMeanAndSCV(0.5, 4), the SCV > 1 branch of the reference:
## mu1 = 2/MEAN, mu2 = mu1/(2*SCV), phi = (1 - mu2/mu1, 1).
k <- 2
mu1 <- 2 / 0.5
mu2 <- mu1 / (2 * 4)
model  <- Network$new(paste0("M/Hyper/", k))
source <- Source$new(model, "mySource")
queue  <- Queue$new(model, "myQueue", SchedStrategy$FCFS)
sink   <- Sink$new(model, "mySink")

cls <- OpenClass$new(model, "myClass")
source$set_arrival(cls, Exp(1))
queue$set_service(cls, Coxian(c(mu1, mu2), c(1 - mu2 / mu1, 1)))
queue$set_number_of_servers(k)

model$link(serial_routing(source, queue, sink))
model
