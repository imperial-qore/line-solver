"""Compare finite LAL AG results with exact CTMC and seeded simulation."""
import numpy as np
import pytest

from examples.advanced.lal.ag_solver_comparison import blocking, certified, compare, minimum


@pytest.mark.parametrize('factory,method', [(certified, 'rcat'), (blocking, 'meanfield'),
                                           (minimum, 'meanfield')])
def test_ctmc_and_ssa_comparisons(factory, method):
    states, actions, ag_result = compare(factory(), method, events=30000, seed=42)
    assert ag_result.converged
    for column in ('SSA serial', 'SSA NRM'):
        np.testing.assert_allclose(states[column], states['CTMC'], atol=.035)
        np.testing.assert_allclose(actions[column], actions['CTMC'], atol=.12)
    if method == 'rcat':
        assert ag_result.exact
        np.testing.assert_allclose(states['AG'], states['CTMC'], atol=1e-12)
        np.testing.assert_allclose(actions['AG'], actions['CTMC'], atol=1e-12)
    else:
        assert not ag_result.exact
    if factory is blocking:
        # The visible discrepancy is a known consequence of independence,
        # not a failure of the simulation or the exact finite solver.
        assert states.loc[('Producer', 'ready'), 'CTMC'] == pytest.approx(.6)
        assert states.loc[('Producer', 'ready'), 'AG'] == pytest.approx(.5505102572)
        assert actions.loc['Producer.send', 'CTMC'] == pytest.approx(1.2)
        assert actions.loc['Producer.send', 'AG'] == pytest.approx(.6061230866)
