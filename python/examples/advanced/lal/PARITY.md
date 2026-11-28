# Getting-started tutorial parity evidence

The parity target is the principal models and analysis operations in the Python
getting-started tutorials at this checkout. LAL is compiled into existing LINE
objects; these checks do not establish a general process-algebra equivalence or
extend SolverAG's supported feature set. Comparisons use numerical tolerances;
seeded simulation checks establish reproducibility for the tested runs, not a
proof for every possible seed or parameter. Output formatting, plotting, and
rendered graphics are not compared.

| Tutorial | Checks against original Python model |
|---|---|
| 01 | Full network structure, AG, LDES at seed 23000 and 10,000 samples. |
| 02 | Fitted (APH) variant; MAM; CTMC cutoffs 2 and 4. The trace-driven variant is refused as non-Markovian (`LINE:unsupported:NonMarkovian`, Replayer), which is what is tested. |
| 03 | Full network structure; CTMC state spaces, generator, event matrices and average table. |
| 04 | Full network structure and routing policy variants; LDES seed 23000, 10,000 samples for RAND and RROBIN. |
| 05 | Full network structure, initial and modified completion flags; NC average and system tables. |
| 06 | Full network structure including cache and popularity parameters; SSA serial seed 1, 20,000 samples. |
| 07 | Full network structure including delayed retrieval configuration; NC and MVA tables, hit and miss ratios and residence time. |
| 08 | Full network structure; fluid response-time CDF; LDES response-time CDF at seed 23000, 10,000 samples. |
| 09 | Full network structure at several routing values; exact MVA objective at all 99 plotted points and fminbound optimum. |
| 10 | Full network structure; CTMC average and waiting measures at cutoff 150; 100,000 sampled event names, nodes and timestamps at seed 23000. |
| 11 | Layered structure and call/reply matrices; layered solver with MVA and external LQNS average metrics. |
| 12 | Stage structures and transition rates; environment/FLD average metrics; per-stage MVA metrics. |
| 13 | Refused as non-Markovian (`LINE:unsupported:NonMarkovian`, Prior service law), which is what is tested. |
| 14 | PS, FCFS multiserver and round-robin structures; PS and FCFS MVA; LDES and SSA on the FCFS case at seed 23000 and 20,000 samples; RAND/RROBIN LDES at seed 23000 and 5,000 samples. |
| 15 | Full loss-network structure; NC exact, NC MCI at seed 23000 and 100,000 samples, and LDES seed 23000 and 100,000 samples. Supplementary bound-analysis model and SCB model have structure and selected bounds comparisons. |
| 16 | Full queueing Petri-net structure; LDES seed 23000 and 200,000 samples; reference queueing network structure and MVA. |
| 17 | Full colored-GSPN structure including modes, inhibitors, weights and initial state; CTMC and SSA seed 23000 and 200,000 samples. |

Tests live in `python/tests/test_lal_tutorial_parity.py` and
`python/tests/test_lal_tutorial_full.py`. Both run with every suite (the
latter's `LAL_FULL_TUTORIALS=1` opt-in was removed on 2026-11-25):

```sh
PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 PYTHONPATH=python \
  OPENBLAS_NUM_THREADS=1 python3 -m pytest \
  python/tests/test_lal_poc.py python/tests/test_lal_tutorials.py \
  python/tests/test_lal_tutorial_parity.py python/tests/test_lal_tutorial_full.py -q
```

The full cache simulation takes several minutes. General model behaviors that
are not exercised by these examples, and modifications or scripts not declared
in LAL, remain outside the scope of these tests.
