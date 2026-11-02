"""Example: Compare UBO and MLE estimators on a closed network."""
import numpy as np
from line_solver import Network, Delay, Queue, Exp, ClosedClass, SchedStrategy, MVA, MetricType
from line_solver.inference import ParamEstimator, SampledMetric

np.random.seed(1)
model = Network('model')
node = [None] * 2
node[0] = Delay(model, 'Delay')
node[1] = Queue(model, 'Queue1', SchedStrategy.PS)
jobclass = [None] * 2
jobclass[0] = ClosedClass(model, 'Class1', 1, node[0], 0)
jobclass[1] = ClosedClass(model, 'Class2', 3, node[0], 0)
node[0].setService(jobclass[0], Exp.fitMean(1.0))
node[0].setService(jobclass[1], Exp.fitMean(1.0))
node[1].setService(jobclass[0], Exp.fitMean(0.1))
node[1].setService(jobclass[1], Exp.fitMean(0.3))
P = model.initRoutingMatrix()
P.set(jobclass[0], jobclass[0], node[0], node[1], 1.0)
P.set(jobclass[0], jobclass[0], node[1], node[0], 1.0)
P.set(jobclass[1], jobclass[1], node[0], node[1], 1.0)
P.set(jobclass[1], jobclass[1], node[1], node[0], 1.0)
model.link(P)

# Data drawn around the closed model's own steady state at the true demands (0.1, 0.3)
mva = MVA(model)
X = mva.getAvgTput()[1, :]
R = mva.getAvgRespT()[1, :]
U = np.sum(mva.getAvgUtil()[1, :])
node[1].setService(jobclass[0], Exp(float('nan')))  # NaN = to be estimated
node[1].setService(jobclass[1], Exp(float('nan')))
model.reset()

n = 1000
ts = np.arange(1, n + 1, dtype=float)
noise = lambda: 1 + (np.random.rand(n) - 0.5) * 0.02  # +/-1%
arvr1_samples = X[0] * noise()
arvr2_samples = X[1] * noise()
util_samples = U * noise()
respt1_samples = R[0] * noise()
respt2_samples = R[1] * noise()

lambda1 = SampledMetric(MetricType.ArvR, ts, arvr1_samples, node[1], jobclass[0])
lambda2 = SampledMetric(MetricType.ArvR, ts, arvr2_samples, node[1], jobclass[1])
respT1 = SampledMetric(MetricType.RespT, ts, respt1_samples, node[1], jobclass[0])
respT2 = SampledMetric(MetricType.RespT, ts, respt2_samples, node[1], jobclass[1])
util = SampledMetric(MetricType.Util, ts, util_samples, node[1])

# UBO
print('\n=== UBO Estimator ===')
options = ParamEstimator.defaultOptions()
options['method'] = 'ubo'
se = ParamEstimator(model, options)
se.addSamples(lambda1); se.addSamples(lambda2)
se.addSamples(respT1); se.addSamples(respT2)
se.addSamples(util)
se.interpolate()
estVal_ubo = se.estimateAt(node[1])
print(f'UBO demands: Class1={estVal_ubo[0]:.4f}, Class2={estVal_ubo[1]:.4f}')

# MLE
print('\n=== MLE Estimator ===')
node[1].setService(jobclass[0], Exp(float('nan')))
node[1].setService(jobclass[1], Exp(float('nan')))
model.reset()
options['method'] = 'mle'
se = ParamEstimator(model, options)
se.addSamples(lambda1); se.addSamples(lambda2)
se.addSamples(respT1); se.addSamples(respT2)
se.addSamples(util)
se.interpolate()
estVal_mle = se.estimateAt(node[1])
print(f'MLE demands: Class1={estVal_mle[0]:.4f}, Class2={estVal_mle[1]:.4f}')

# UBO fits the open law R = D/(1-U), so closed-network data bias it; MLE evaluates the closed model itself
print('\n=== Comparison ===')
print('True demands: Class1=0.1000, Class2=0.3000')
print(f'UBO:  Class1={estVal_ubo[0]:.4f}, Class2={estVal_ubo[1]:.4f}')
print(f'MLE:  Class1={estVal_mle[0]:.4f}, Class2={estVal_mle[1]:.4f}')

solver = MVA(model)
print(f'\nSOLVER: {solver.getName()}')
avgTable = solver.getAvgTable()
print(avgTable)
