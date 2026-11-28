# AG, CTMC and SSA comparison

Run from the repository root:

```sh
PYTHONPATH=python OPENBLAS_NUM_THREADS=1 python3 python/examples/advanced/lal/ag_solver_comparison.py
```

This compares the same finite LAL composition with exact reachable CTMC,
certified RCAT or mean-field AG, and the serial and next-reaction SSA methods.
The values below use 30,000 events per SSA run, seed 42, and 10% event warm-up.
The simulation columns are single seeded estimates, not confidence intervals.

| Model and measure | CTMC | AG | SSA serial | SSA NRM |
| --- | ---: | ---: | ---: | ---: |
| Certified active–passive: `A.send` throughput | 2.000000 | 2.000000 | 1.969765 | 2.013099 |
| Certified active–passive: `A.a` probability | 0.500000 | 0.500000 | 0.493242 | 0.498917 |
| Blocking handshake: `Producer.send` throughput | 1.200000 | 0.606123 | 1.200767 | 1.200767 |
| Blocking handshake: `Producer.ready` probability | 0.600000 | 0.550510 | 0.597096 | 0.597096 |
| Minimum with phase changes: `A.mark` throughput | 2.500000 | 2.500000 | 2.514994 | 2.492423 |
| Minimum with phase changes: `A.phase_0` probability | 0.561224 | 0.562500 | 0.559292 | 0.548444 |

The certified model meets the implementation's rational product-form checks;
its AG and CTMC results agree. For the handshake, the mean-field assumption
loses the correlation between the producer and server and underestimates the
send throughput by about 49.5%. Its local ready probability is also different.
Normalizing the product of the approximate marginals on the reachable states
can hide that marginal error, so `getAGDiagnostics(compare_ctmc=True)` reports
local marginal and action-throughput errors separately.

The separate grouped AG method fixes this two-agent case by keeping the
producer and server together. Its throughput is 1.2, matching CTMC:

```python
from examples.advanced.lal.ag_solver_comparison import blocking
from line_solver import SolverAG

solver = SolverAG(blocking(), method='grouped', groups=[['Producer', 'Server']])
print(solver.getActTable())
```

With all agents in one group, the method uses the exact reachable CTMC. With
multiple groups, independence between groups remains an approximation.

The minimum example synchronizes two MMAP marks, changing both phases at once.
The mean-field result is close in these measures for this example; this is not
a general accuracy guarantee. Both SSA methods implement the same event rule,
but a seeded simulation estimate is subject to sampling error. All three
examples are finite; they do not establish equivalence for arbitrary models.
