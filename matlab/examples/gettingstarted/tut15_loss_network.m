% Tutorial 15: two-class finite-capacity loss network

model = Network('LossNetwork');
source = Source(model, 'Source');
delay = Delay(model, 'Delay');
sink = Sink(model, 'Sink');

class1 = OpenClass(model, 'Class1');
class2 = OpenClass(model, 'Class2');
source.setArrival(class1, Exp(0.3));
source.setArrival(class2, Exp(0.2));
delay.setService(class1, Exp(1.0));
delay.setService(class2, Exp(0.8));

P = model.initRoutingMatrix();
P{class1, class1}(source, delay) = 1.0;
P{class1, class1}(delay, sink) = 1.0;
P{class2, class2}(source, delay) = 1.0;
P{class2, class2}(delay, sink) = 1.0;
model.link(P);

region = model.addRegion({delay});
region.setGlobalMaxJobs(5);
region.setClassMaxJobs(class1, 3);
region.setClassMaxJobs(class2, 3);
region.setDropRule(class1, true);
region.setDropRule(class2, true);

ncTable = NC(model).getAvgTable()
mciTable = NC(model, 'method', 'mci', 'samples', 1e5, 'seed', 23000).getAvgTable()
ldesTable = LDES(model, 'seed', 23000, 'samples', 1e5).getAvgTable()
