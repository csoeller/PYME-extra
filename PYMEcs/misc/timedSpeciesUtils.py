"""Conformity check for TSF (timeslot format) dictionaries, e.g. loaded via json.loads().
   Code written with assistance of Claude AI 21/12/2026
"""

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
# - it checks a hash (possaibly read in from a JSON string/file that checksfor conformity
# - the hash is the first argument to the function
# - check that the 'format' key is present and evaluates to 'TSF'
# - check that the 'version' key is present and <= an optional version argument to the function which defaults to '1.0'
# - check that the 'timeslot' key is present and its value is a possibly empty hash
# - the hash should contain key-value pairs with the key consisting of only letters and digist and starting with a letter
# - the values should be 2-value arrays representing floating point intervals
# - all interavls should be in the positive floating point range including 0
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
