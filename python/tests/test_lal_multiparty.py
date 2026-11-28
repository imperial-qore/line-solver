"""Atomic synchronizations with multiple input and output participants."""
import numpy as np

from examples.advanced.lal.atomic_transfer import atomic_transfer
from line_solver.lal import Agent, Composition


def test_two_inputs_two_outputs_are_atomic_and_block_on_any_participant():
    compiled = atomic_transfer().get_struct()
    source = ('full', 'full', 'empty', 'empty')
    destination = ('empty', 'empty', 'full', 'full')
    row = compiled.events['First.move'][compiled.states.index(source)]
    assert row.sum() == 2
    assert row[compiled.states.index(destination)] == 2
    # A missing input or unavailable output disables the entire transfer.
    for state in [('empty', 'full', 'empty', 'empty'),
                  ('full', 'empty', 'empty', 'empty'),
                  ('full', 'full', 'full', 'empty'),
                  ('full', 'full', 'empty', 'full')]:
        assert compiled.events['First.move'][compiled.states.index(state)].sum() == 0


def test_many_to_one_and_file_syntax():
    first = Agent('First', states=['full', 'empty'], initial='full')
    first.active('full', 'move', rate=2, target='empty')
    second = Agent('Second', states=['full', 'empty'], initial='full')
    second.passive('full', 'take', target='empty')
    target = Agent('Target', states=['empty', 'full'], initial='empty')
    target.passive('empty', 'put', target='full')
    model = Composition(first, second, target)
    model.synchronize(first.action('move'), second.action('take'), target.action('put'))
    file_model = Composition.from_string('''
        agent First { state full, empty; initial full;
                      full: (move, rate=2) -> empty; }
        agent Second { state full, empty; initial full;
                       full: (take, passive) -> empty; }
        agent Target { state empty, full; initial empty;
                       empty: (put, passive) -> full; }
        system { synchronize First.move -> Second.take, Target.put; }
    ''')
    compiled, parsed = model.get_struct(), file_model.get_struct()
    np.testing.assert_array_equal(parsed.generator, compiled.generator)
    np.testing.assert_array_equal(parsed.events['First.move'], compiled.events['First.move'])
    row = compiled.events['First.move'][compiled.initial]
    assert row.sum() == 2
    assert row[compiled.states.index(('empty', 'empty', 'full'))] == 2
