import numpy as np
import pytest

from line_solver.lal import Agent, Composition, parse, compile_model

SOURCE = '''
param r = 2;
agent A { state a,b; initial a;
  a: (send, rate = r) -> b;
  b: (done, passive) -> a;
}
agent B { state a,b; initial a;
  a: (receive, passive) -> b;
  b: (finish, rate = 3) -> a;
}
system { synchronize A.send -> B.receive; synchronize B.finish -> A.done; }
'''

def test_handshake_generator_and_blocking():
    c = compile_model(parse(SOURCE))
    a = c.states.index(('a','a')); b = c.states.index(('b','b'))
    assert c.generator[a,b] == 2
    assert c.generator[b,a] == 3
    assert np.allclose(c.generator.sum(axis=1), 0)
    # Receiver busy blocks the send, and no spontaneous passive action fires.
    assert not np.any(c.generator[c.states.index(('a','b'))])


def test_passive_weights_and_self_events():
    text = '''agent A { state a; initial a; a: (x, rate = 6) -> a; }
    agent B { state b,c; initial b; b: (y, passive, weight = 1) -> b;
    b: (y, passive, weight = 2) -> c; }
    system { synchronize A.x -> B.y; }'''
    c = compile_model(parse(text))
    assert c.events['A.x'][0,0] == 2
    assert c.events['A.x'][0,1] == 4
    assert c.generator[0,0] == -4
    assert c.generator[0,1] == 4


def test_rejects_invalid_roles_and_parameters():
    with pytest.raises(ValueError, match='Unknown parameter'):
        parse('agent A { state a; initial a; a: (x, rate = missing) -> a; }')
    with pytest.raises(ValueError, match='Unconnected passive'):
        parse('agent A { state a; initial a; a: (x, passive) -> a; }')
    with pytest.raises(ValueError, match='positive'):
        parse('param r = 0; agent A { state a; initial a; }')


def make_composition():
    producer = Agent('A', states=['a', 'b'], initial='a')
    producer.active('a', 'send', rate=2, target='b')
    producer.passive('b', 'done', target='a')
    server = Agent('B', states=['a', 'b'], initial='a')
    server.passive('a', 'receive', target='b')
    server.active('b', 'finish', rate=3, target='a')
    model = Composition(producer, server)
    model.synchronize(producer.action('send'), server.action('receive'))
    model.synchronize(server.action('finish'), producer.action('done'))
    return model, producer


def test_programmatic_and_file_semantics_match():
    model, _ = make_composition()
    a, b = model.get_struct(), compile_model(parse(SOURCE))
    assert a.states == b.states and a.initial == b.initial
    np.testing.assert_array_equal(a.generator, b.generator)
    assert a.events.keys() == b.events.keys()
    for label in a.events:
        np.testing.assert_array_equal(a.events[label], b.events[label])


def test_programmatic_mutation_is_reflected_and_old_result_is_independent():
    model, agent = make_composition()
    before = model.get_struct()
    agent.active('a', 'tick', rate=4, target='a')
    after = model.get_struct()
    assert 'A.tick' not in before.events
    assert after.events['A.tick'][0, 0] == 4
    np.testing.assert_array_equal(before.generator, after.generator)


def test_programmatic_validation_and_passive_weights():
    a = Agent('A', states=['a'], initial='a').active('a', 'x', rate=6, target='a')
    b = Agent('B', states=['b', 'c'], initial='b')
    b.passive('b', 'y', target='b', weight=1).passive('b', 'y', target='c', weight=2)
    model = Composition(a, b).synchronize(a.action('x'), b.action('y'))
    result = model.get_struct()
    np.testing.assert_array_equal(result.events['A.x'][0], [2, 4])
    with pytest.raises(ValueError, match='positive'):
        a.active('a', 'bad', rate=0, target='a')
    with pytest.raises(ValueError, match='Unknown state'):
        b.passive('missing', 'y', target='b')
    with pytest.raises(ValueError, match='only active'):
        Composition(a, b).synchronize(b.action('y'), a.action('x'))
    with pytest.raises(ValueError, match='Unconnected passive'):
        Composition(a, b).get_struct()
