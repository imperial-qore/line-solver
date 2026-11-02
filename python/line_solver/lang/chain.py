"""
A service chain: the classes a job can switch among (Chain.m).

Copyright (c) 2012-2026, Imperial College London
All rights reserved.
"""


class Chain:
    """A chain of a Network, as returned by ``Network.get_chains()``.

    Attributes:
        name: 'Chain1', 'Chain2', ... in model order.
        classes: the JobClass objects of the chain.
        classnames: their names.
        visits: per class, the station visit ratios within the chain.
        index: per class, its 1-based index in the model.
        completes: per class, whether a visit to its reference station completes a cycle.
    """

    def __init__(self, name):
        self.name = name
        self.classes = []
        self.classnames = []
        self.visits = []
        self.index = []
        self.completes = []

    def get_name(self):
        return self.name

    def set_name(self, name):
        self.name = name
        return self

    def set_visits(self, jobclass, v):
        self.visits[self.get_class(jobclass.name)] = v
        return self

    def add_class(self, jobclass, v=None, index=None):
        idx = self.get_class(jobclass.name)
        completes = getattr(jobclass, 'completes', True)
        if idx >= 0:
            self.classes[idx] = jobclass
            self.classnames[idx] = jobclass.name
            self.visits[idx] = v
            self.index[idx] = index
            self.completes[idx] = completes
        else:
            self.classes.append(jobclass)
            self.classnames.append(jobclass.name)
            self.visits.append(v)
            self.index.append(index)
            self.completes.append(completes)
        return self

    def has_class(self, class_name):
        return self.get_class(class_name) >= 0

    def get_class(self, class_name):
        """0-based position of the class named `class_name` (case-insensitive), or -1."""
        for i, c in enumerate(self.classes):
            if c.name.lower() == class_name.lower():
                return i
        return -1

    def get_classes(self):
        return list(self.classes)

    def __repr__(self):
        return "Chain('{0}', classes={1})".format(self.name, self.classnames)

    getName = get_name
    setName = set_name
    setVisits = set_visits
    addClass = add_class
    hasClass = has_class
    getClass = get_class
    getClasses = get_classes
