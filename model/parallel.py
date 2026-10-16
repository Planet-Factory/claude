'''Sharing work between several processor cores.

Most of the model is numpy arithmetic on whole arrays, which runs on one
core. The exception worth sharing out is the hyperviscosity's direct (LU)
solve, which takes about 40% of each timestep at 1,200 pixels, and more on
larger grids. It solves each layer separately, so groups of layers can be
solved at the same time on different cores:

    x = parallel.by_layer(lu.solve, values)    # the same as lu.solve(values)

This uses threads, which share the model's arrays (nothing is copied
between processes). Threads only run at the same time while Python is
waiting for compiled code that lets go of Python's lock (the "GIL"), as
scipy's LU solve does; numpy's ordinary arithmetic is too quick, one call at
a time, to gain anything from being split up.

The layers are always split into the same groups (LAYERS_PER_GROUP), with
any number of cores, so the results are exactly the same whatever the
number of cores. (Solving several layers together rounds slightly
differently from solving them one at a time, and in a model of the weather
tiny differences grow.)

The most cores a run uses is set by run.cores in the settings
(set_max_cores).'''
import os
from concurrent.futures import ThreadPoolExecutor

import numpy as np

# the number of layers in each group solved at once. Solving 4 layers
# together is as fast, per layer, as solving all 20 at once (one at a time
# is ~40% slower), and gives 5 groups to share out among the cores
LAYERS_PER_GROUP = 4


def default_cores():
    '''the number of cores used for "auto": half the processors the
    computer reports, as most have two per physical core ("hyper-threading"),
    and two threads on one core gain little here (and leave the computer
    less responsive)'''
    return max(1, (os.cpu_count() or 1) // 2)


# the most processor cores a run uses (see set_max_cores)
MAX_CORES = default_cores()
# the threads that the work is shared between (made when first needed)
_threads = None


def set_max_cores(cores):
    '''use at most cores processor cores (a number, or "auto": see default_cores)'''
    global MAX_CORES, _threads
    cores = default_cores() if cores == 'auto' else int(cores)
    if cores != MAX_CORES and _threads is not None:
        _threads.shutdown()
        _threads = None
    MAX_CORES = cores


def by_layer(function, values):
    '''function(values), worked out for groups of layers (columns of values)
    at the same time, on up to MAX_CORES cores. function must treat each
    column on its own, and return one column for each column it is given
    (e.g. lu.solve)'''
    groups = [values[:, start:start + LAYERS_PER_GROUP] for start in range(0, values.shape[1], LAYERS_PER_GROUP)]
    if MAX_CORES == 1:
        return np.hstack([function(group) for group in groups])
    global _threads
    if _threads is None:
        _threads = ThreadPoolExecutor(MAX_CORES)
    return np.hstack(list(_threads.map(function, groups)))
