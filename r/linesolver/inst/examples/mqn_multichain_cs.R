## mqn_multichain_cs -- the R twin of
## matlab/examples/basic/mixedQN/mqn_multichain_cs.m: a MIXED network of three
## chains over a think-time Delay and three queues. Chain 1 is two closed
## classes (InteractiveA, 3 jobs; InteractiveB, 2 jobs) that switch into each
## other at the WebServer; chain 2 is two open classes (BatchA, BatchB) that do
## the same; chain 3 is one open class (ExternalLoad). ClosedClass(model, name,
## N, refstat) has priority 0. Exp.fitMean(m) is Exp(1/m).
model <- Network$new("mqn_multichain")
think  <- Delay$new(model, "ThinkingTime")
web    <- Queue$new(model, "WebServer", SchedStrategy$FCFS)
app    <- Queue$new(model, "AppServer", SchedStrategy$PS)
dat    <- Queue$new(model, "DataServer", SchedStrategy$FCFS)
source <- Source$new(model, "Source")
sink   <- Sink$new(model, "Sink")

iA <- ClosedClass$new(model, "InteractiveA", 3, think, 0)
iB <- ClosedClass$new(model, "InteractiveB", 2, think, 0)
bA <- OpenClass$new(model, "BatchA", 0)
bB <- OpenClass$new(model, "BatchB", 0)
ex <- OpenClass$new(model, "ExternalLoad", 0)

think$set_service(iA, Exp(1 / 1.5))
think$set_service(iB, Exp(1 / 2.0))
cl <- list(iA, iB, bA, bB, ex)
means <- list(web = c(0.4, 0.5, 0.3, 0.35, 0.2),
              app = c(0.8, 1.0, 0.6, 0.7, 0.5),
              dat = c(0.5, 0.6, 1.2, 1.5, 0.8))
st <- list(web = web, app = app, dat = dat)
for (k in names(st)) for (r in 1:5) st[[k]]$set_service(cl[[r]], Exp(1 / means[[k]][r]))

source$set_arrival(bA, Exp(0.1))
source$set_arrival(bB, Exp(0.05))
source$set_arrival(ex, Exp(0.05))

P <- model$init_routing_matrix()
## chain 1: closed, switching at the WebServer
P$set(iA, iA, think, web, 1)
P$set(iA, iA, web, app, 0.7)
P$set(iA, iB, web, app, 0.3)
P$set(iA, iA, app, dat, 1)
P$set(iA, iA, dat, think, 1)
P$set(iB, iB, think, web, 1)
P$set(iB, iB, web, app, 0.8)
P$set(iB, iA, web, app, 0.2)
P$set(iB, iB, app, dat, 1)
P$set(iB, iB, dat, think, 1)
## chain 2: open, switching at the WebServer
P$set(bA, bA, source, web, 1)
P$set(bA, bA, web, app, 0.6)
P$set(bA, bB, web, app, 0.4)
P$set(bA, bA, app, dat, 1)
P$set(bA, bA, dat, sink, 1)
P$set(bB, bB, source, web, 1)
P$set(bB, bB, web, app, 0.7)
P$set(bB, bA, web, app, 0.3)
P$set(bB, bB, app, dat, 1)
P$set(bB, bB, dat, sink, 1)
## chain 3: open, no switching
P$set(ex, ex, source, web, 1)
P$set(ex, ex, web, app, 1)
P$set(ex, ex, app, dat, 1)
P$set(ex, ex, dat, sink, 1)
model$link(P)
model

## The reference prints getAvgChainTable, and that is what the golden holds. Its
## MVA runs at SolverMVA's own iter_tol (mvaOptions), which is the default here.
golden_view <- "chain"
