"""Replay the 17 archived 32-in-58 terminal records and their auxiliary tests."""
import copy
from fractions import Fraction
import gzip
import json
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("This proof check requires Python assertions. Remove -O.")

HERE = Path(__file__).resolve().parent / "modules"
sys.path.insert(0, str(HERE))
import verifyspectrum as six
import replayspectrum as six2
import verifyband8 as eight
import replayband8 as eight2
import verifyunequal32 as unequal
import replayunequal32 as unequal2
import verifysharp14 as sharp
import replaysharp14 as sharp2
import verifyfull32 as middle
import replayfull32 as middle2
import sinefull32 as phase
import replaysinefull32 as phase2


def rows(name):
    path = HERE / name
    with (gzip.open(path) if name.endswith(".gz") else path.open("rb")) as f:
        return [json.loads(line) for line in f]


def corrected(row):
    # At S' >= 116 the lower cutoff row stored in the historical files
    # is stronger as a scalar expression, hence remains nonnegative.
    from math import comb
    assert row[:6] == [29, 0, 0, 0, 0, 11600]
    p = Fraction(240,29*28)
    slack = p*(496-comb(58,2)*p)
    assert p == Fraction(60,203) and slack == Fraction(3120,1421)
    assert slack == 16*p*13/28 > 0
    for spectrum in ([(496,1),(comb(58,2)-496,0)],
                     [(1,16-Fraction(240,29)),(comb(58,2)-1,p)]):
        assert sum(a*y for a,y in spectrum) == 496
        assert sum(a*(y*(y-p)-(y-p)**2) for a,y in spectrum) == slack
    den, indices, mults = row[-3:]
    def price(i):
        return mults[i]*(1 if i in indices else den)
    constant, weight = price(6), price(len(mults)-1)
    assert constant>0 and weight>0
    centered = weight*(comb(58,2)*p*p-992*p-116)
    stored = weight*(-496*p-116)
    assert constant+weight*slack+centered == constant+stored
    assert constant-weight*slack+centered != constant+stored
    print("r 8 trace adjustment", p, slack, "reverse sign rejected")


def altered(check, record):
    bad = copy.deepcopy(record)
    bad[-1][-1] += 1
    try:
        check(bad)
    except AssertionError:
        return
    raise AssertionError("changed multiplier passed")


def run():
    totals = [0, 0, 0]
    checked = 0

    def tally(r, result, replay):
        nonlocal checked
        assert result == replay
        checked += 1
        for i, v in enumerate(result):
            totals[i] += v
        print("r", r, "multipliers, pivots, zero coordinates", *result)

    def compare(r, direct, replay, row):
        a = direct(row)
        b = replay(row)
        assert a[:4] == b[:4]
        tally(r, (a[0], a[2], a[3]), (b[0], b[2], b[3]))
        altered(direct, row)

    for r,name,expected,direct,replay in [
        (3,"spectrum",[13,13],six,six2),
        (4,"band8",[12,13],eight,eight2)]:
        row,=rows(name+".jsonl.gz")
        assert row[:2]==expected
        k,l,_,caps,edges,y=row
        tally(r,direct.check(row)[:3],replay.replay(k,l,caps,edges,y))
        altered(direct.check,row)

    # P covers the upper tail of the one-body squared deviation. Q covers
    # the interval from zero through the lower threshold of P.
    data = rows("unequal32.jsonl.gz")
    assert [r[:7] for r in data] == [
        [5, 29, "P", 0, 52, 300, 450],
        [5, 29, "Q", 0, 39, 0, 295],
        [6, 29, "P", 0, 52, 400, 480],
        [6, 29, "Q", 410, 40, 0, 362],
    ]
    for i, row in enumerate(data):
        upper = None if row[2] == "P" else Fraction(data[i-1][5], 1000)
        compare(row[0], lambda y: unequal.check(y, upper),
                lambda y: unequal2.replay(y, upper), row)

    # Every nested price used in a profile must itself be proved.
    lines, mixed = sharp.tables()
    assert (lines, mixed) == sharp2.input_data()
    assert (len(lines),len(mixed))==(18,22)
    assert all(t[0] == 29 for t in lines + mixed)
    assert all(len(t) == 5 and 1 <= t[1] <= 11 for t in lines)
    for t in mixed:
        assert sharp.price(t) == sharp2.gram(t)
    print("r 7 single-prefix and nested prices", len(lines), len(mixed))
    data = rows("sharp14.jsonl.gz")
    assert len(data) == 7
    bounds = [0, 1200, 600, 310, 160, 100, 50, 0]
    for i, row in enumerate(data):
        m, upper, h, _, lower = row[:5]
        assert m == 29 and (upper, lower) == (bounds[i], bounds[i+1])
        assert (h == 0) == (i == 0)
        compare(7, sharp.verify, sharp2.replay, row)

    # The two front records exclude Delta >= 2.30 and S' >= 116.
    # The remaining records have closed bands meeting at Delta = .25.
    data = rows("full32.jsonl.gz")
    assert [r[:6] for r in data] == [
        [29, 0, 2300, 0, 0, 0],
        [29, 0, 0, 0, 0, 11600],
        [29, 2300, 250, 597, 200, 0],
        [29, 250, 0, 609, 200, 0],
    ]
    corrected(data[1])
    assert middle.limits[29] == (116, 334)
    tree, = rows("sectorsfull32.jsonl.gz")
    assert tree[:4] == [29, 3, 140, 17810]
    with middle.extend(middle.active, middle2.active):
        direct = middle.active.check(tree)
        replay = middle2.active.replay(*tree)
        assert direct == replay == (16, 6, 448)
        print("r 8 sector tree", *direct)
        for row in data:
            m, upper, _, h = row[:4]
            compare(8, middle.read, middle2.read, row)
            if upper:
                print("r 8 profile and spectral checks", upper, h,
                      middle.certify(m, upper, h), middle.spectral(m, upper, h),
                      middle2.profile(m, upper, h), middle2.boundary(m, upper, h))

    # These mutate temporary polynomial parameters, so perform them last.
    phase.phases()
    phase2.phases()
    assert checked == 17 and totals == [13439,6200,1846]
    print("Totals for", checked, "records", *totals)
    print("All 17 final-multiplier alterations rejected")


if __name__ == "__main__":
    run()
