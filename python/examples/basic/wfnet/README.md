# Workflow net (WF-net) examples

`WorkflowNet` (`line_solver/api/wfn/`) models a business process as a WF-net
(van der Aalst, 1998): a Petri net with one source place `i`, one sink place
`o`, and every node on a path from `i` to `o`. A case is a token put in `i`.
Each example asserts its results against a closed form, so it fails loudly
rather than printing a wrong number. Every `.py` script has a `.ipynb` twin.

| Example | Shows | Checked against |
|---|---|---|
| `wfnet_serial` | `check_soundness`, `get_cycle_time_analysis` (mean, variance, percentiles, token-time per place), `to_workflow` | mean 4.5 and variance 5.75 of a hypoexponential |
| `wfnet_and_xor` | AND and XOR blocks, choice weights, `to_network('forkjoin')`, `get_case_metrics` | E[max(Exp(1),Exp(2))] + 3/4 * 1/4 + 1/4 * 2 |
| `wfnet_nonsp_sound` | a sound net that is not block-structured: exact analysis and `to_network('spn')` work, `to_workflow` refuses | E[max(A+C, max(A,B)+D)] = 23/8 |
| `wfnet_unsound` | the soundness report: improper completion, deadlock with a dead transition, unboundedness | the witness markings |
| `wfnet_resource` | `set_resource`, `get_resource_loads`, both network targets under a Poisson stream | M/M/1 with load 0.5, cycle time 1 |
| `wfnet_closed` | `set_closed_cases(3)`, `check_soundness(3)`, closed analysis | saturated single server, throughput 2/3 |
| `wfnet_pnml` | `save_pnml` and `WorkflowNet.from_pnml` | the cycle time survives the round trip |

## What each method answers

- `get_cycle_time` / `get_cycle_time_analysis`: the exact phase-type law of
  the duration of ONE case with nothing else in the system, for any sound net
  with phase-type firing times (series-parallel or not).
- `to_network('forkjoin')`: block-structured nets only. Many cases, queueing
  at shared resources, case identity kept through every AND-join. Solve it
  with MVA (fork-join approximations), JMT or LDES.
- `to_network('spn')`: any sound net. Its tokens are uncoloured, so with many
  cases an AND-join may combine tokens of different cases, and a resource
  serves its waiting tasks in random order. SolverSSA and SolverLDES simulate
  it; SolverCTMC and SolverJMT do not support transitions that create tokens.

## Running

```bash
cd python/examples/basic/wfnet
python3 wfnet_serial.py
```
