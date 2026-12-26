"""Conformity check for TSF (timeslot format) dictionaries, e.g. loaded via json.loads().
   Code written with assistance of Claude AI 21/12/2026
"""
from PYMEcs.pyme_warnings import warn

import math
import re

MAX_TIMESLOTS = 10
_KEY_RE = re.compile(r'[A-Za-z][A-Za-z0-9]*')   # used with fullmatch
_VERSION_RE = re.compile(r'v?(\d+(?:\.\d+)*)')   # accepts "v1.0" and "1.0"


def _parse_version(v):
    """Return a tuple of ints for a version string like 'v1.0' / '1.0', or None if malformed."""
    if not isinstance(v, str):
        return None
    m = _VERSION_RE.fullmatch(v.strip())
    if not m:
        return None
    parts = [int(p) for p in m.group(1).split('.')]
    while len(parts) > 1 and parts[-1] == 0:   # so that 1.0 == 1.0.0 == 1
        parts.pop()
    return tuple(parts)


def _is_number(x):
    return (isinstance(x, (int, float)) and not isinstance(x, bool)
            and math.isfinite(x))

# specs for this functions are as follows:
# - it checks a hash (possibly read in from a JSON string/file) for conformity
# - the hash is the first argument to the function
# - check that the 'format' key is present and evaluates to 'TSF'
# - check that the 'version' key is present and <= an optional version argument to the function which defaults to '1.0'
# - check that the 'timeslots' key is present and its value is a possibly empty hash
# - the hash should contain key-value pairs with the key consisting of only letters and digist and starting with a letter
# - the values should be 2-value arrays representing floating point intervals
# - all intervals should be in the positive floating point range including 0
# - all intervals should be specified so that the first number is strictly lower than the second
# - the intervals should be non overlapping
# - up to 10 key-value pairs are allowed
# - the API function should return True if all checks are ok
# - it should return False if any check fails and it should optionally return an error message about which check failed

def check_tsf(ts, max_version='1.0', return_msg=False):
    """
    Check that `ts` conforms to the TSF format.

    ts          -- the dict to check (e.g. from json.loads)
    max_version -- highest accepted version (default '1.0'); 'v' prefix optional
    return_msg  -- if False (default) return a bool;
                   if True return a tuple (bool, message), where message is
                   '' on success and describes the failed check otherwise.
    """
    def fail(msg):
        return (False, msg) if return_msg else False

    if not isinstance(ts, dict):
        return fail("argument is not a dict")

    # --- format
    if 'format' not in ts:
        return fail("missing key 'format'")
    if ts['format'] != 'TSF':
        return fail(f"'format' is {ts['format']!r}, expected 'TSF'")

    # --- version
    if 'version' not in ts:
        return fail("missing key 'version'")
    have = _parse_version(ts['version'])
    if have is None:
        return fail(f"'version' {ts['version']!r} is not a valid version string")
    limit = _parse_version(max_version)
    if limit is None:
        return fail(f"max_version {max_version!r} is not a valid version string")
    if have > limit:
        return fail(f"'version' {ts['version']!r} is higher than allowed {max_version!r}")

    # --- timeslots
    if 'timeslots' not in ts:
        return fail("missing key 'timeslots'")
    slots = ts['timeslots']
    if not isinstance(slots, dict):
        return fail("'timeslots' is not a dict")
    if len(slots) > MAX_TIMESLOTS:
        return fail(f"'timeslots' has {len(slots)} entries, maximum is {MAX_TIMESLOTS}")

    intervals = []
    for key, val in slots.items():
        if not isinstance(key, str) or not _KEY_RE.fullmatch(key):
            return fail(f"timeslot key {key!r} must contain only letters and digits "
                        f"and start with a letter")
        if not isinstance(val, (list, tuple)) or len(val) != 2:
            return fail(f"timeslot {key!r}: value must be an array of exactly 2 numbers")
        lo, hi = val
        if not (_is_number(lo) and _is_number(hi)):
            return fail(f"timeslot {key!r}: all interval values must be finite numbers")
        if lo < 0 or hi < 0:
            return fail(f"timeslot {key!r}: all interval values must be >= 0")
        if not lo < hi:
            return fail(f"timeslot {key!r}: first value ({lo}) must be strictly lower "
                        f"than second ({hi})")
        intervals.append((lo, hi, key))

    # --- non-overlap (touching endpoints are allowed, i.e. intervals are half-open)
    intervals.sort()
    for (lo1, hi1, k1), (lo2, hi2, k2) in zip(intervals, intervals[1:]):
        if lo2 < hi1:
            return fail(f"timeslots {k1!r} and {k2!r} overlap")

    return (True, '') if return_msg else True


if __name__ == '__main__':
    import copy
    import json

    good = json.loads('''{
        "format": "TSF", "version": "v1.0",
        "timeslots": {
            "P39R1": [305864.0, 3916012.0],
            "P1R1":  [5240121.0, 8850382.0],
            "P39R2": [10174971.0, 13785205.0],
            "P1R2":  [15109699.0, 18719987.0]
        }}''')

    def variant(**changes):
        d = copy.deepcopy(good)
        d.update(changes)
        return d

    cases = [
        ("good",                good,                                               True),
        ("empty timeslots",     variant(timeslots={}),                              True),
        ("no format",           {k: v for k, v in good.items() if k != 'format'},   False),
        ("wrong format",        variant(format='XYZ'),                              False),
        ("version too high",    variant(version='v1.1'),                            False),
        ("no timeslots",        {k: v for k, v in good.items() if k != 'timeslots'}, False),
        ("timeslots is list",   variant(timeslots=[]),                              False),
        ("bad key (digit 1st)", variant(timeslots={'1A': [0, 1]}),                  False),
        ("bad key (underscore)", variant(timeslots={'A_1': [0, 1]}),                False),
        ("3-value interval",    variant(timeslots={'A': [0, 1, 2]}),                False),
        ("negative",            variant(timeslots={'A': [-1, 1]}),                  False),
        ("equal bounds",        variant(timeslots={'A': [1, 1]}),                   False),
        ("reversed",            variant(timeslots={'A': [2, 1]}),                   False),
        ("overlap",             variant(timeslots={'A': [0, 5], 'B': [4, 8]}),      False),
        ("touching",            variant(timeslots={'A': [0, 5], 'B': [5, 8]}),      True),
        ("11 slots",            variant(timeslots={f'S{i}': [i, i + 0.5] for i in range(11)}), False),
        ("10 slots",            variant(timeslots={f'S{i}': [i, i + 0.5] for i in range(10)}), True),
    ]
    ok = True
    for name, data, expected in cases:
        result, msg = check_tsf(data, return_msg=True)
        status = 'ok  ' if result == expected else 'FAIL'
        ok &= result == expected
        print(f"{status} {name:22} -> {result!s:5} {msg}")
    print("version 1.1 allowed with max_version='1.1':",
          check_tsf(variant(version='v1.1'), max_version='1.1'))
    raise SystemExit(0 if ok else 1)

#############################################################################
# Visualisation of TSF (timeslot format) dictionaries that passed check_tsf()
#############################################################################

from datetime import datetime, timedelta

import matplotlib
import matplotlib.pyplot as plt
from matplotlib.colors import Colormap, ListedColormap
from matplotlib.ticker import FuncFormatter

DEFAULT_TIME_FORMAT = '%Y-%m-%d %H:%M:%S'
MONOCHROME = 'tab:blue'
_QUALITATIVE_MAX_COLORS = 20   # ListedColormaps up to this size (tab10, Set2, ...) are cycled


def _slot_colors(keys_in_time_order, color_scheme):
    """Map each slot key to a colour. Slots are coloured in order of their start time."""
    if color_scheme is None:
        return {k: MONOCHROME for k in keys_in_time_order}

    if isinstance(color_scheme, Colormap):
        cmap = color_scheme
    else:
        try:
            cmap = matplotlib.colormaps[color_scheme]
        except KeyError:
            raise ValueError(
                f"unknown color_scheme {color_scheme!r}; use None or a matplotlib "
                f"colormap name such as 'tab10', 'Set2', 'viridis', 'plasma', 'coolwarm'"
            ) from None

    n = len(keys_in_time_order)
    if isinstance(cmap, ListedColormap) and cmap.N <= _QUALITATIVE_MAX_COLORS:
        # qualitative palette: distinct colours, cycled if there are more slots than colours
        return {k: cmap(i % cmap.N) for i, k in enumerate(keys_in_time_order)}
    # continuous palette: sample evenly across the colormap, left to right in time
    return {k: cmap(0.5 if n == 1 else i / (n - 1)) for i, k in enumerate(keys_in_time_order)}


def plot_tsf(ts, start_time=None, time_format=DEFAULT_TIME_FORMAT, color_scheme=None, font_size=None):
    """
    Plot the timeslots of a TSF dict as horizontal bars and return the matplotlib Figure.

    ts           -- TSF dict that has already been validated with check_tsf()
                    (interval values are in milliseconds)
    start_time   -- optional absolute time at which relative time 0 occurs, either a
                    datetime or a string in `time_format`. If given, a second x-axis
                    showing absolute time is drawn below the seconds axis.
    time_format  -- strftime/strptime format for start_time and the absolute-time axis
                    (default '%Y-%m-%d %H:%M:%S')
    color_scheme -- None (default): all bars in one colour. Otherwise the name of a
                    matplotlib colormap (or a Colormap object). Qualitative maps
                    ('tab10', 'Set2', 'Dark2', 'Paired', ...) give each slot a distinct
                    colour in start-time order, cycling if there are more slots than
                    colours; continuous maps ('viridis', 'plasma', 'coolwarm', ...) are
                    sampled evenly from the first to the last slot in time.
    """
    slots = ts['timeslots']
    colors = _slot_colors(sorted(slots, key=lambda k: slots[k][0]), color_scheme)

    # --- resolve the start time (before creating any figure, so errors leak nothing)
    t0 = None
    if start_time is not None:
        if isinstance(start_time, str):
            t0 = datetime.strptime(start_time, time_format)
        elif isinstance(start_time, datetime):
            t0 = start_time
        else:
            raise TypeError("start_time must be None, a str or a datetime")

    fig, ax = plt.subplots(figsize=(10, 3.2 if t0 is None else 4.2))

    bar_height = 0.4
    for key, (lo_ms, hi_ms) in slots.items():
        lo, hi = lo_ms / 1000.0, hi_ms / 1000.0
        ax.barh(0, hi - lo, left=lo, height=bar_height,
                color=colors[key], edgecolor='black', align='center')
        ax.text((lo + hi) / 2, bar_height / 2 + 0.03, key,
                ha='center', va='bottom', fontsize=font_size)

    # --- x axis: seconds, 0 .. maximal interval time
    x_max = max((hi for _, hi in slots.values()), default=0) / 1000.0
    ax.set_xlim(0, x_max if x_max > 0 else 1.0)
    ax.set_xlabel('time [s]')

    # --- y axis: single level, no ticks; headroom for the labels
    ax.set_ylim(-0.5, 0.8)
    ax.set_yticks([])
    for side in ('left', 'right', 'top'):
        ax.spines[side].set_visible(False)

    # --- optional second x axis in absolute time, placed below the seconds axis
    if t0 is not None:
        def fmt(x, _pos):
            return (t0 + timedelta(seconds=x)).strftime(time_format)

        sec = ax.secondary_xaxis(-0.40, functions=(lambda x: x, lambda x: x))
        sec.xaxis.set_major_formatter(FuncFormatter(fmt))
        sec.set_xlabel('time of day')
        plt.setp(sec.get_xticklabels(), rotation=30, ha='right')

    ax.set_title('Timed Species timing protocol')
    fig.tight_layout()
    return fig

def tsf_slot_triples(ts):
    """
    Return the timeslots of a TSF dict as a list of [name, first, last] triples,
    ordered by interval position (lowest first). Values are in ms, as in the input.

    ts must already have passed check_tsf(); the intervals are then non-overlapping,
    so ordering by start time also orders by end time.
    """
    return [[key, lo, hi]
            for key, (lo, hi) in sorted(ts['timeslots'].items(), key=lambda kv: kv[1][0])]

# find a TimedSpeciesFromFile module from the pipeline recipe
def findtsff(pipeline,warnings=True):
    from PYMEcs.recipes.localisations import TimedSpeciesFromFile
    tsff = None
    # search/check for instance
    for mod in pipeline.recipe.modules:
        if isinstance(mod,TimedSpeciesFromFile):
            tsff = mod
            break
    if tsff is None:
        if warnings:
            warn("we rely on the TimedSpeciesFromFile module being present.\n\n" +
                 "Can't find such a module, please add the TimedSpeciesFromFile module to your recipe.\n\nAborting...")
        return None
    else:
        return tsff
