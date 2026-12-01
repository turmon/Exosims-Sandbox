r'''yield_accumulator: a dict of accumulators, for the yield analyses'''


class YieldAccumulator(dict):
    r'''Custom accumulator with initial empty-list except for special cases.

    This accumulator allows us to accumulate various quantities into
    bins defined at runtime in yield_analysis().
    '''
    def __init__(self, *args, **kw):
        super(YieldAccumulator, self).__init__(*args, **kw)

    def __missing__(self, key):
        if type(key) is not str:
            raise KeyError(key) # disallow
        if key.startswith('exoE_'):
            # basic counter for exo-Earths
            new_value = 0.0
        elif key.startswith('set_'):
            # set accumulator for "is this a new observation"
            new_value = set()
        else:
            new_value = [] # default to list
        self[key] = new_value
        return new_value
