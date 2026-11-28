"""Experimental declarative queueing-network subset of LAL.

Each line is a declaration; names are identifiers and strings can be quoted.
The compiler builds native LINE objects and does not evaluate arbitrary code.
"""
import shlex
from dataclasses import dataclass

@dataclass(frozen=True)
class NetworkSpec:
    name: str
    declarations: tuple


def _trace_path(name):
    """Resolve a replayer trace path: as given, else from the LINE repo root.

    Tutorial files name traces relative to the repo root
    (python/examples/...), while pytest runs from python/.
    """
    from pathlib import Path
    p = Path(name)
    if not p.is_absolute() and not p.exists():
        alt = Path(__file__).resolve().parents[3] / p
        if alt.exists():
            p = alt
    return str(p.resolve())


def _matrix_arg(token):
    """A vector or matrix argument written as JSON, e.g. ``[[-2,1],[0,-3]]``."""
    import json
    import numpy as np
    try:
        return np.asarray(json.loads(token), dtype=float)
    except (ValueError, TypeError) as exc:
        raise ValueError(f'expected a JSON vector or matrix, got {token!r}') from exc


def markovian_distribution(dist, args, numeric=float):
    """Build one of the Markovian laws LAL admits from a declaration.

    ``exp RATE``, ``erlang RATE PHASES``, ``erlang_mean_order MEAN PHASES``,
    ``hyperexp P RATE1 RATE2``, ``ph ALPHA T``, ``aph ALPHA T``,
    ``coxian RATES PROBS``, ``map D0 D1``, ``mmpp2 L0 L1 S0 S1``,
    ``mmap D0 D1 D11 ... D1K``, ``bmap D0 D1 ... DB``, ``mph ALPHA S EXITS``,
    ``immediate now`` and ``disabled``. Matrices are JSON.
    """
    from line_solver import APH, Coxian, Disabled, Erlang, Exp, HyperExp, Immediate, MAP, PH
    from line_solver.distributions.markovian import BMAP, MMPP2, MPH, MarkedMAP
    n = len(args)
    if dist == 'exp' and n == 1: return Exp(numeric(args[0]))
    if dist == 'erlang' and n == 2: return Erlang(numeric(args[0]), int(args[1]))
    if dist == 'erlang_mean_order' and n == 2: return Erlang.fit_mean_and_order(numeric(args[0]), int(args[1]))
    if dist == 'hyperexp' and n == 3: return HyperExp(numeric(args[0]), numeric(args[1]), numeric(args[2]))
    if dist == 'ph' and n == 2: return PH(_matrix_arg(args[0]), _matrix_arg(args[1]))
    if dist == 'aph' and n == 2: return APH(_matrix_arg(args[0]), _matrix_arg(args[1]))
    if dist == 'coxian' and n == 2: return Coxian(_matrix_arg(args[0]), _matrix_arg(args[1]))
    if dist == 'map' and n == 2: return MAP(_matrix_arg(args[0]), _matrix_arg(args[1]))
    if dist == 'mmpp2' and n == 4: return MMPP2(*(numeric(a) for a in args))
    if dist == 'mmap' and n >= 3: return MarkedMAP([_matrix_arg(a) for a in args], K=n - 2)
    if dist == 'bmap' and n >= 2: return BMAP([_matrix_arg(a) for a in args])
    if dist == 'mph' and n == 3:
        return MPH(_matrix_arg(args[0]), _matrix_arg(args[1]), list(_matrix_arg(args[2])))
    if dist == 'immediate' and n == 1 and args[0] == 'now': return Immediate()
    if dist == 'disabled' and n == 0: return Disabled()
    return None


def parse_network(text):
    lines = []
    for number, line in enumerate(text.splitlines(), 1):
        try:
            words = shlex.split(line, comments=True)
        except ValueError as exc:
            raise ValueError(f'line {number}: {exc}') from exc
        if words:
            lines.append((number, words))
    if not lines or len(lines[0][1]) != 2 or lines[0][1][0] != 'network':
        raise ValueError('Expected network NAME as first declaration')
    return NetworkSpec(lines[0][1][1], tuple(lines[1:]))


def build_network(spec, parameters=None):
    from line_solver import (Network, Source, Sink, Queue, Delay, OpenClass,
                             ClosedClass, SchedStrategy, RoutingStrategy, Router, Place, Transition, TimingStrategy, Cache, ReplacementStrategy, Zipf, DiscreteSampler, Immediate, Prior, Exp, Erlang, Replayer)
    values = dict(parameters or {})
    declared = set()
    def numeric(token):
        if token in values:
            return float(values[token])
        if token.startswith('1-') and token[2:] in values:
            return 1.0 - float(values[token[2:]])
        return float(token)
    model = Network(spec.name)
    nodes, classes = {}, {}
    routes = []
    links = []
    dispatches = []
    region_specs = []
    modes = {}
    for line, w in spec.declarations:
        try:
            kind = w[0]
            if kind == 'param' and len(w) == 3:
                if w[1] in declared: raise ValueError('duplicate parameter')
                declared.add(w[1]); values.setdefault(w[1], float(w[2]))
            elif kind == 'node' and len(w) >= 3:
                _, name, typ, *options = w
                if name in nodes: raise ValueError(f'duplicate node {name}')
                if typ == 'source' and not options: obj = Source(model, name)
                elif typ == 'sink' and not options: obj = Sink(model, name)
                elif typ == 'delay' and not options: obj = Delay(model, name)
                elif typ == 'router' and not options: obj = Router(model, name)
                elif typ == 'place' and len(options) <= 1: obj = Place(model, name, getattr(SchedStrategy, options[0])) if options else Place(model, name)
                elif typ == 'transition' and not options: obj = Transition(model, name)
                elif typ == 'cache' and len(options) == 3: obj = Cache(model, name, int(options[0]), int(options[1]), getattr(ReplacementStrategy, options[2]))
                elif typ == 'queue' and len(options) in (1, 2):
                    obj = Queue(model, name, getattr(SchedStrategy, options[0]))
                    if len(options) == 2: obj.set_number_of_servers(int(options[1]))
                else: raise ValueError('invalid node declaration')
                nodes[name] = obj
            elif kind == 'class' and len(w) in (3, 5):
                _, name, typ, *args = w
                if name in classes: raise ValueError(f'duplicate class {name}')
                if typ == 'open' and not args: obj = OpenClass(model, name)
                elif typ == 'closed' and len(args) == 2: obj = ClosedClass(model, name, int(args[0]), nodes[args[1]])
                else: raise ValueError('invalid class declaration')
                classes[name] = obj
            elif kind in ('arrival', 'service') and len(w) >= 5:
                _, node, cls, dist, *args = w
                d = markovian_distribution(dist, args)
                if d is not None: pass
                elif dist == 'prior_gaussian' and len(args) == 5:
                    import numpy as np
                    lo, hi, count, mean, sd = args
                    rates = np.linspace(float(lo), float(hi), int(count))
                    probs = np.exp(-0.5 * ((rates - float(mean)) / float(sd)) ** 2); probs /= probs.sum()
                    d = Prior([Exp(float(rate)) for rate in rates], probs.tolist())
                elif dist == 'replayer_aph' and len(args) == 1:
                    d = Replayer(_trace_path(args[0])).fit_aph()
                elif dist == 'replayer' and len(args) == 1:
                    d = Replayer(_trace_path(args[0]))
                else: raise ValueError('unsupported distribution')
                getattr(nodes[node], 'set_arrival' if kind == 'arrival' else 'set_service')(classes[cls], d)
            elif kind == 'route' and len(w) == 6:
                routes.append((w[1], w[2], w[3], w[4], numeric(w[5])))
            elif kind == 'completes' and len(w) == 3:
                if w[2] not in ('true', 'false'): raise ValueError('completes requires true or false')
                classes[w[1]].completes = w[2] == 'true'
            elif kind == 'cache_read_zipf' and len(w) == 5:
                nodes[w[1]].set_read(classes[w[2]], Zipf(float(w[3]), int(w[4])))
            elif kind == 'cache_read_discrete' and len(w) > 3:
                weights = [float(x) for x in w[3:]]; total = sum(weights)
                nodes[w[1]].set_read(classes[w[2]], DiscreteSampler([v / total for v in weights]))
            elif kind in ('cache_hit', 'cache_miss') and len(w) == 4:
                getattr(nodes[w[1]], 'set_hit_class' if kind == 'cache_hit' else 'set_miss_class')(classes[w[2]], classes[w[3]])
            elif kind == 'cache_retrieval' and len(w) == 5:
                nodes[w[1]].set_retrieval_system(classes[w[2]], classes[w[3]], nodes[w[4]])
            elif kind == 'mode' and len(w) in (4, 5):
                _, node, name, timing, *args = w
                mode = nodes[node].add_mode(name); modes[(node, name)] = mode
                if timing == 'immediate' and not args: nodes[node].set_timing_strategy(mode, TimingStrategy.IMMEDIATE)
                elif timing != 'immediate' and markovian_distribution(timing, args) is not None:
                    nodes[node].set_distribution(mode, markovian_distribution(timing, args))
                else: raise ValueError('invalid mode timing')
            elif kind in ('enable', 'inhibit', 'fire') and len(w) == 6:
                _, node, mode, cls, place, value = w
                method = {'enable': 'set_enabling_conditions', 'inhibit': 'set_inhibiting_conditions', 'fire': 'set_firing_outcome'}[kind]
                getattr(nodes[node], method)(modes[(node,mode)], classes[cls], nodes[place], int(value))
            elif kind == 'weight' and len(w) == 4:
                nodes[w[1]].set_firing_weights(modes[(w[1],w[2])], float(w[3]))
            elif kind == 'state' and len(w) >= 3:
                counts = [int(v) for v in w[2:]]
                nodes[w[1]].set_state(counts[0] if len(counts) == 1 else counts)
            elif kind == 'link' and len(w) == 3:
                links.append((w[1], w[2]))
            elif kind == 'dispatch' and len(w) == 4:
                dispatches.append((w[1], w[2], w[3]))
            elif kind == 'region' and len(w) == 4:
                region_specs.append((w[1], int(w[2]), int(w[3])))
            else: raise ValueError(f'unknown or invalid declaration {kind!r}')
        except (ValueError, KeyError, AttributeError, IndexError) as exc:
            raise ValueError(f'line {line}: {exc}') from exc
    unknown = set(parameters or {}) - declared
    if unknown: raise ValueError(f'unknown parameters: {sorted(unknown)}')
    routing = model.init_routing_matrix()
    for c1, c2, n1, n2, prob in routes:
        if not 0 <= prob <= 1: raise ValueError('routing probability must be in [0, 1]')
        routing.set(classes[c1], classes[c2], nodes[n1], nodes[n2], prob)
    if routes and links: raise ValueError('route and link declarations cannot be mixed')
    if routes: model.link(routing)
    for a, b in links: model.add_link(nodes[a], nodes[b])
    for node, cls, strategy in dispatches:
        nodes[node].set_routing(classes[cls], getattr(RoutingStrategy, strategy))
    for node, capacity, class_capacity in region_specs:
        region = model.add_region(nodes[node])
        region.set_global_max_jobs(capacity)
        for cls in classes.values():
            region.set_class_max_jobs(cls, class_capacity)
            region.set_drop_rule(cls, True)
    # LAL admits Markovian specifications only (LINE:unsupported:NonMarkovian)
    from .markov import check_network
    check_network(model)
    return model
