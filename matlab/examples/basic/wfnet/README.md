# Workflow net (WF-net) examples

`WorkflowNet` (`matlab/src/api/wfn/`) models a business process as a WF-net
(van der Aalst, 1998): a Petri net with one source place `i`, one sink place
`o`, and every node on a path from `i` to `o`. A case is a token put in `i`.
Each example asserts its results against a closed form, so it fails loudly
rather than printing a wrong number.

| Example | Shows | Checked against |
|---|---|---|
| `wfnet_serial.m` | `checkSoundness`, `getCycleTimeAnalysis` (mean, variance, percentiles, token-time per place), `toWorkflow` | mean 4.5 and variance 5.75 of a hypoexponential |
| `wfnet_and_xor.m` | AND and XOR blocks, choice weights, `toNetwork('forkjoin')`, `getCaseMetrics` | E[max(Exp(1),Exp(2))] + 3/4 * 1/4 + 1/4 * 2 |
| `wfnet_nonsp_sound.m` | a sound net that is not block-structured: exact analysis and `toNetwork('spn')` work, `toWorkflow` refuses | E[max(A+C, max(A,B)+D)] = 23/8 |
| `wfnet_unsound.m` | the soundness report: improper completion, deadlock with a dead transition, unboundedness | the witness markings |
| `wfnet_resource.m` | `setResource`, `getResourceLoads`, both network targets under a Poisson stream | M/M/1 with load 0.5, cycle time 1 |
| `wfnet_closed.m` | `setClosedCases(3)`, `checkSoundness(3)`, closed analysis | saturated single server, throughput 2/3 |
| `wfnet_pnml.m` | `savePNML` and `WorkflowNet.fromPNML` | the cycle time survives the round trip |

## What each method answers

- `getCycleTime` / `getCycleTimeAnalysis`: the exact phase-type law of the
  duration of ONE case with nothing else in the system, for any sound net
  with phase-type firing times (series-parallel or not).
- `toNetwork('forkjoin')`: block-structured nets only. Many cases, queueing
  at shared resources, case identity kept through every AND-join. Solve it
  with MVA (fork-join approximations), JMT or LDES.
- `toNetwork('spn')`: any sound net. Its tokens are uncoloured, so with many
  cases an AND-join may combine tokens of different cases, and a resource
  serves its waiting tasks in random order. SolverSSA and SolverLDES simulate
  it; SolverCTMC and SolverJMT do not support transitions that create tokens.

## Running

```matlab
lineStart
run('examples/basic/wfnet/wfnet_serial.m')
```

`allExamples` runs all seven.
