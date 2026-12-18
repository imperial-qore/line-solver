# LINE Solver Python Examples

This directory contains Jupyter notebook examples demonstrating various features of the LINE solver. Examples are organized into subdirectories by category.

## Directory Structure

- **agentModels/** - Agent-based modeling examples
- **cdfRespT/** - Cumulative distribution function of response times
- **cyclicPolling/** - Cyclic polling system examples
- **fcRegion/** - Feasible capacity region analysis
- **initState/** - Initial state configuration examples
- **layeredCQ/** - Layered networks with caching
- **loadDependent/** - Load-dependent service examples
- **passAndSwap/** - Pass-and-swap (order-independent) queues with swapping graphs
- **randomEnv/** - Random environment models
- **rewardModel/** - Reward models and reinforcement learning routing examples
- **stateDepRouting/** - State-dependent routing
- **stateProbabilities/** - State probability analysis examples
- **switchoverTimes/** - Switchover time modeling

## Running Examples

Each subdirectory contains Jupyter notebooks that can be run individually:

```bash
# Navigate to advanced directory
cd python/advanced

# Run a specific example
jupyter notebook closedQN/example_closedModel_1.ipynb
```

## Notes

- Examples demonstrate various LINE solver features including different solver algorithms (MVA, NC, LQNS, etc.)
- Some examples may require additional dependencies or external tools (e.g., LQNS solver)
- The Python version is a native implementation at functional parity with MATLAB on the example suite; where a solver does not support a model feature it refuses the model by name rather than falling back