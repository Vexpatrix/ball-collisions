"""Check the rational cone star and the certified moving-ball trajectories."""

import argparse
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
from time import perf_counter

from flint import arb, ctx, fmpq


def dot(left, right):
    return sum(x * y for x, y in zip(left, right, strict=True))


def difference(left, right):
    return [x - y for x, y in zip(left, right, strict=True)]


def flight_time(gap, rate, speed, pair):
    # The exact gap is nonnegative by induction, even when its ball straddles 0.
    if rate > 0 or (rate.is_zero() and gap > 0):
        return None
    if not rate < 0:
        raise ValueError(f"unresolved approach at {pair}")
    discriminant = rate * rate - speed * gap
    if discriminant < 0:
        return None
    if not discriminant > 0:
        raise ValueError(f"unresolved or grazing contact at {pair}")
    time = gap / (-rate + discriminant.sqrt())
    if not time > 0:
        raise ValueError(f"unresolved positive flight time at {pair}")
    return time


def replay(positions, velocities, pairs, limit):
    sequence = []
    while True:
        candidates = []
        for i, j in pairs:
            r = difference(positions[j], positions[i])
            w = difference(velocities[j], velocities[i])
            time = flight_time(dot(r, r) - 4, dot(r, w), dot(w, w), (i, j))
            if time is not None:
                candidates.append((time, i, j))
        if not candidates:
            return sequence
        time, i, j = min(candidates, key=lambda item: item[0].mid())
        for other_time, a, b in candidates:
            if (a, b) != (i, j) and not time < other_time:
                raise ValueError(f"unresolved ordering at event {len(sequence) + 1}")
        if len(sequence) >= limit:
            raise ValueError(f"more than {limit} events in one direction")
        positions = [
            [x + v * time for x, v in zip(point, velocity, strict=True)]
            for point, velocity in zip(positions, velocities, strict=True)
        ]
        # The separation of the colliding centers is exactly two at the root.
        normal = [r / 2 for r in difference(positions[j], positions[i])]
        normal_speed = dot(difference(velocities[j], velocities[i]), normal)
        if not normal_speed < 0:
            raise ValueError(f"unresolved incoming normal speed at {(i, j)}")
        impulse = [normal_speed * u for u in normal]
        velocities[i] = [v + dv for v, dv in zip(velocities[i], impulse, strict=True)]
        velocities[j] = difference(velocities[j], impulse)
        sequence.append([i, j])


def certify(data, bits, limit):
    ctx.prec = bits
    n, d = data["n"], data["d"]
    if n < 2 or d < 1 or len(data["state"]) != 2 * n * d:
        raise ValueError("inconsistent state dimensions")
    if not all(isinstance(value, str) for value in data["state"]):
        raise ValueError("state coordinates must be exact decimal strings")
    exact = [Fraction(value) for value in data["state"]]
    coordinates = [arb(fmpq(value.numerator, value.denominator)) for value in exact]
    blocks = [coordinates[offset:offset + d] for offset in range(0, len(coordinates), d)]
    positions, velocities = blocks[:n], blocks[n:]
    pairs = tuple(combinations(range(n), 2))
    for i, j in pairs:
        r = difference(positions[j], positions[i])
        if not dot(r, r) > 4:
            raise ValueError(f"unresolved initial separation at {(i, j)}")
    forward = replay(positions, velocities[:], pairs, limit)
    backward = replay(positions, [[-v for v in row] for row in velocities], pairs, limit)
    return {
        "count": len(forward) + len(backward),
        "forward": len(forward),
        "backward": len(backward),
        "sequence": backward[::-1] + forward,
    }


def verify_star():
    # Unit directions are the stereographic data printed in Section 5.
    rays = []
    for a, b in ((21, -360), (874, -2086), (-772, 355), (842, 883)):
        a, b = Fraction(a, 1000), Fraction(b, 1000)
        denominator = 1 + a * a + b * b
        rays.append((2 * a / denominator, 2 * b / denominator,
                     (denominator - 2) / denominator))
    weights = [[2 if i == j else dot(u, v) for j, v in enumerate(rays)]
               for i, u in enumerate(rays)]
    if any(dot(u, u) != 1 for u in rays) or any(
        weights[i][j] >= 0 for i, j in combinations(range(4), 2)
    ):
        raise ValueError("invalid cone-star rays")

    gaps = list(map(Fraction, ("0.536", "0.0005", "0.036", "0.428")))
    rates = list(map(Fraction, ("-0.872", "-0.025", "-0.116", "-1")))
    for leaf in "232423212324232":
        e = int(leaf) - 1
        hits = sorted((-g / v, i) for i, (g, v) in enumerate(zip(gaps, rates))
                      if v < 0)
        if not hits:
            raise ValueError("the cone-star word ended early")
        dt, first = hits[0]
        if first != e or dt <= 0 or (len(hits) > 1 and hits[1][0] <= dt):
            raise ValueError("unexpected or simultaneous cone-star contact")
        gaps = [g + dt * v for g, v in zip(gaps, rates)]
        if gaps[e] != 0 or any(g <= 0 for i, g in enumerate(gaps) if i != e):
            raise ValueError("invalid star gap at contact")
        rates = [v - rates[e] * w for v, w in zip(rates, weights[e])]
    if min(rates) <= 0:
        raise ValueError("final cone-star rates are not separating")
    print("Rational cone star: 15 reflections", flush=True)


def check_spatial(name, data, sequence):
    # The first four centres in each spatial witness are affinely independent.
    points = list(map(Fraction, data["state"][:12]))
    a, b, c = (difference(points[i:i + 3], points[:3]) for i in (3, 6, 9))
    det = sum(a[i] * (b[(i + 1) % 3] * c[(i + 2) % 3]
                       - b[(i + 2) % 3] * c[(i + 1) % 3]) for i in range(3))
    if not det:
        raise ValueError(f"{name} does not span three dimensions")

    if name == "star5_3d_19":
        block = [[0, int(leaf)] for leaf in "232423212324232"]
        if sequence[3:18] != block:
            raise ValueError("unexpected five-ball star block")
    elif name == "tree7_3d_52":
        edges = {(0, 1), (0, 2), (0, 3), (0, 4), (2, 5), (2, 6)}
        if {tuple(pair) for pair in sequence[8:50]} != edges:
            raise ValueError("unexpected seven-ball tree block")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("names", nargs="*", help="verify only these trajectory IDs")
    args = parser.parse_args()
    path = Path(__file__).with_name("trajectories.json")
    states = json.loads(path.read_text(encoding="ascii"))
    verify_star()
    for name in args.names or states:
        if name not in states:
            parser.error(f"unknown trajectory {name}")
        start = perf_counter()
        data = states[name]
        result = certify(data, data["bits"], limit=5000)
        if result["sequence"] != data["word"]:
            raise ValueError(f"{name}: collision word differs from the record")
        if data["d"] == 3:
            check_spatial(name, data, result["sequence"])
        seconds = perf_counter() - start
        print(f"{name}: {result['count']} collisions ({seconds:.3f} s)", flush=True)


if __name__ == "__main__":
    main()
