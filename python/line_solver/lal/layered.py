"""Experimental declarations for the introductory layered model."""
import shlex


def build_layered(text):
    from line_solver import LayeredNetwork, Processor, Task, Entry, Activity, SchedStrategy, Exp
    rows = [(n, shlex.split(line, comments=True)) for n, line in enumerate(text.splitlines(), 1)]
    rows = [(n, w) for n, w in rows if w]
    if not rows or len(rows[0][1]) != 2 or rows[0][1][0] != 'layered':
        raise ValueError('expected layered NAME')
    model = LayeredNetwork(rows[0][1][1]); objects = {}
    for line, w in rows[1:]:
        try:
            if w[0] == 'processor' and len(w) == 4:
                objects[w[1]] = Processor(model, w[1], int(w[2]), getattr(SchedStrategy, w[3]))
            elif w[0] == 'task' and len(w) == 5:
                objects[w[1]] = Task(model, w[1], float(w[2]), getattr(SchedStrategy, w[3])).on(objects[w[4]])
            elif w[0] == 'think' and len(w) == 3:
                objects[w[1]].set_think_time(Exp.fit_mean(float(w[2])))
            elif w[0] == 'entry' and len(w) == 3:
                objects[w[1]] = Entry(model, w[1]).on(objects[w[2]])
            elif w[0] == 'activity' and len(w) == 4:
                objects[w[1]] = Activity(model, w[1], Exp.fit_mean(float(w[3]))).on(objects[w[2]])
            elif w[0] == 'bind' and len(w) == 3: objects[w[1]].bound_to(objects[w[2]])
            elif w[0] == 'call' and len(w) == 4: objects[w[1]].synch_call(objects[w[2]], float(w[3]))
            elif w[0] == 'reply' and len(w) == 3: objects[w[1]].replies_to(objects[w[2]])
            else: raise ValueError('unknown or invalid declaration')
        except (KeyError, ValueError, AttributeError) as exc:
            raise ValueError(f'line {line}: {exc}') from exc
    from .markov import check_layered
    check_layered(model)
    return model
