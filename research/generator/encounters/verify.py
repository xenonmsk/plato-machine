"""Check the three close-encounter records against one another and 205 references.

Quick mode takes the supplied integration enclosures as inputs. Replay mode
additionally reconstructs the requested flows and requires equality of the
complete witness, including the derivative bounds. Neither method infers
novelty outside the stated finite comparison.
"""

import argparse
import hashlib
import importlib.util
import sys
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / 'verification' / 'arb_chain'))

from chain import NATIVE, ctx, ensure
from evidence import exact, inspect
from prove import parse

# Load the packaged atlas reader, regardless of any installed "atlas" package.
spec = importlib.util.spec_from_file_location("local_atlas", ROOT / "atlas/verify.py")
atlas = importlib.util.module_from_spec(spec)
spec.loader.exec_module(atlas)
import arithmetic
import turn_check

IDS = ('S0385_8_7_-1', 'S0388_11_9_1', 'S0417_8_7_1')


def span(lo, hi):
    ensure(0 < lo <= hi, 'positive ordered interval expected')
    return lo, hi


def shape(intervals, factor):
    sides = [span(*(factor(t) for t in pair)) for pair in intervals]
    ensure(len(sides) == 2 and sides[0][1] <= sides[1][0] and sides[1][1] <= 1,
           'expected two ordered short sides normalized by the longest')
    return sides


def archive():
    for name, count in [('a01', 100), ('five', 5)]:
        value = parse((ROOT / 'data' / (name + '.json')).read_bytes())
        denom = int(value['denominator'])
        ensure(denom > 0 and len(value['orbits']) == count, 'comparison file')
        def read(t):
            return Q(int(t), denom)
        seen = set()
        for orbit in value['orbits']:
            key = orbit['id']
            ensure(key not in seen, 'duplicate reference label')
            seen.add(key)
            pairs, periods = [], set()
            for brake in orbit['phases']:
                pairs.append(shape(brake['sides_num'], read))
                clock = brake['T_star']
                periods.add(span(read(clock['lo_num']), read(clock['hi_num'])))
            ensure(len(pairs) == 2 and len(periods) == 1, 'reference phases')
            yield name + '/' + key, periods.pop(), pairs


def entry(key, packet):
    brakes = [shape(t['sides'], exact) for t in packet['brakes']]
    ensure(len(brakes) == 2, 'two brakes required')
    return key, span(*map(exact, packet['T_star'])), brakes


def gap(x, y):
    return max(0, x[0] - y[1], y[0] - x[1])


def compare(u, v):
    first, period, phases = u
    second, other_period, other_phases = v
    mismatch = min(
        max(gap(a, b) for p, q in zip(phases, order, strict=True)
            for a, b in zip(p, q, strict=True))
        for order in (other_phases, other_phases[::-1])
    )
    return gap(period, other_period), mismatch, first, second


def validate(key, replay):
    src = HERE / 'records' / key
    rec = parse(src.with_suffix('.jsonl').read_bytes())
    receipt = src.with_suffix('.receipt.json')
    stored = parse(receipt.read_bytes())
    w = stored['witness']
    ensure(rec['id'] == key and w['precision'] == 352, 'record mismatch')
    ensure(stored['format'] == 'trisolaris.chain-replay.v1'
           and stored['backend'] == 'arb-scaled', 'unexpected proof mode')
    ctx.prec = 352
    exact_report = arithmetic.read(receipt)
    bracket = turn_check.inspect(src.with_suffix('.turn.json'))
    ensure(bracket['id'] == key, 'close pass mismatch')
    link = inspect(w, rec)
    ensure(link == stored['link'], 'stored certificate link differs')
    ensure(exact_report['steps'] == link['steps'] and exact_report['linearly_unstable'],
           'geometry or stability')
    if replay in (key, 'all'):
        same = hashlib.sha256(NATIVE.read_bytes()).hexdigest() == stored['native_sha256']
        print(key, 'Same native executable:', same, flush=True)
        atlas.replay(key, w, 1)
    print(key, link['steps'], 'physical interval steps,',
          w['norm'], 'contraction and instability checks passed', flush=True)
    return entry(key, link)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replay', choices=IDS + ('all',))
    opt = parser.parse_args()
    ctx.prec = 352
    refs = list(archive())
    for _, rec, raw in atlas.read_records():
        key = rec['id']
        w = atlas.get_proof(key, raw)
        ensure(w is not None, 'missing atlas proof')
        refs.append(entry('atlas/' + key, inspect(w, rec)))
    ensure(len(refs) == 205, 'reference count')
    tested = []
    for key in IDS:
        solution = validate(key, opt.replay)
        tested.extend(compare(solution, b) for b in refs)
        # A time shift exchanges the two rest shapes. It must not be counted.
        ensure(compare(solution, (key, solution[1], solution[2][::-1]))[:2] == (0, 0),
               'reversal negative control')
        refs.append(solution)
    ensure(len(tested) == 618, 'comparison count')
    periods = min(tested)
    shapes = min(tested, key=lambda x: x[1])
    ensure(periods[0] > Q('0.83246') and shapes[1] > Q('0.008319'),
           'separation bound failed')
    print('618 comparisons. Smallest gaps (rounded for display)')
    print('T*', float(periods[0]), *periods[2:])
    print('shape', float(shapes[1]), *shapes[2:])
    if not opt.replay:
        print('Readback only. No flow was reintegrated.')


if __name__ == '__main__':
    main()
