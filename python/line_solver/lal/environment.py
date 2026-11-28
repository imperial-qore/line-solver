"""Experimental environment declarations over a LAL queueing network."""
import shlex
from .network import parse_network, build_network


def build_environment(text, base):
    from line_solver import Environment, Exp
    rows = [(n, shlex.split(line, comments=True)) for n, line in enumerate(text.splitlines(), 1)]
    rows = [(n, w) for n, w in rows if w]
    if not rows or len(rows[0][1]) != 2 or rows[0][1][0] != 'environment':
        raise ValueError('expected environment NAME')
    stages = [w for _, w in rows[1:] if w[0] == 'stage']
    env = Environment(rows[0][1][1], len(stages)); by_name = {}
    for n, w in rows[1:]:
        try:
            if w[0] == 'stage' and len(w) == 6:
                _, name, category, node, cls, rate = w
                if name in by_name: raise ValueError('duplicate stage')
                model = build_network(parse_network(base))
                station = model.getNodeByName(node)
                jobclass = next(c for c in model.classes if c.name == cls)
                station.set_service(jobclass, Exp(float(rate)))
                idx = len(by_name); by_name[name] = idx
                env.addStage(idx, name, category, model)
            elif w[0] == 'switch' and len(w) == 4:
                env.addTransition(by_name[w[1]], by_name[w[2]], Exp(float(w[3])))
            else: raise ValueError('invalid declaration')
        except (ValueError, KeyError, AttributeError, StopIteration) as exc:
            raise ValueError(f'line {n}: {exc}') from exc
    from .markov import check_environment
    check_environment(env)
    return env
