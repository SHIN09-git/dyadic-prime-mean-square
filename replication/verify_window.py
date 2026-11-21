"""Certify the band-limited majorant for the dyadic PNT mean square."""
import argparse
import json
from pathlib import Path

import flint
from flint import arb, ctx, fmpq

from cert_common import demand, get_ordinates


def majorant_constants():
    width = arb(6)
    center = arb(fmpq(19, 30))
    height = arb(fmpq(81, 20))
    b = width / 2
    log_two = arb(2).log()
    demand(0 < center < log_two and b * center < arb.pi()
           and b * (log_two - center) < arb.pi(), "Outside the central sinc lobe")
    left = 1 / (b * center).sinc() ** 2
    right = 4 / (b * (log_two - center)).sinc() ** 2
    demand(left < height and right < height, "Endpoint majorization failed")
    return width, height * arb.pi() / b, left, right


def pair_sums(ordinates, width):
    # Positive and negative ordinates give identical ordered sums.
    weights = [1 / (y * y + fmpq(1, 4)).sqrt() for y in ordinates]
    diagonal = 2 * sum((w * w for w in weights), arb(0))
    direct = arb(0)
    rolling = arb(0)
    active_weight = arb(0)
    active_moment = arb(0)
    first = 0
    pairs = 0
    for i, y in enumerate(ordinates):
        while first < i and y - ordinates[first] > width:
            active_weight -= weights[first]
            active_moment -= weights[first] * ordinates[first]
            first += 1
        if first < i:
            demand(y - ordinates[first] < width, "Indeterminate pair at cutoff")
        pairs += i - first
        inside = sum((weights[j] * (1 - (y - ordinates[j]) / width)
                      for j in range(first, i)), arb(0))
        direct += weights[i] * inside
        rolling += weights[i] * ((1 - y / width) * active_weight
                                + active_moment / width)
        active_weight += weights[i]
        active_moment += weights[i] * y
    direct = diagonal + 4 * direct
    rolling = diagonal + 4 * rolling
    demand(direct.overlaps(rolling), "Two evaluations of the pair sum disagree")
    return diagonal, direct, rolling, pairs


def tail_bound(T, width):
    # All ordinates with max(gamma,eta)>T, for both signs and both orders.
    log_t = T.log()
    two_pi = 2 * arb.pi()
    two_A = arb(fmpq(14, 25))
    bracket = ((width / (2 * two_pi) + two_A) * (log_t ** 2 - log_t)
               + two_A * two_pi.log() * log_t)
    return 4 * bracket / ((1 - width / T) * two_pi * T)


def verify(height, bits, zero_path=None):
    demand(bits >= 80 and height >= 100, "Use at least 80 bits and T >= 100")
    ctx.prec = bits
    cutoff = arb(height)
    count_ball = cutoff.zeta_nzeros()
    count_integer = count_ball.unique_fmpz()
    demand(count_integer is not None and count_ball == arb(count_integer),
           "Zero count not proved exact")
    count = int(count_integer)
    all_y = get_ordinates(count + 1)
    y = all_y[:-1]
    demand(y[-1] < cutoff < all_y[-1], "Cutoff lies in a zero ball")
    width, multiplier, left, right = majorant_constants()
    demand(2 * y[0] > width, "Opposite signs might contribute")
    diag, direct, rolling, num_pairs = pair_sums(y, width)
    tail = tail_bound(cutoff, width)
    head = multiplier * direct
    remainder = multiplier * tail
    upper = head + remainder
    demand(upper.overlaps(multiplier * (rolling + tail)), "Total enclosures disagree")
    if zero_path:
        with Path(zero_path).open("w", encoding="ascii", newline="\n") as stream:
            stream.write("# positive index | enclosing Arb ball of ordinate\n")
            for index, ordinate in enumerate(all_y, 1):
                stream.write(f"{index}\t{ordinate.str(30)}\n")
    report = {
        "method": "sinc-squared window",
        "python_flint": flint.__version__, "flint": flint.__FLINT_VERSION__,
        "precision_bits": bits, "T": height, "N_T": count,
        "last_included_ordinate": y[-1].str(22),
        "first_excluded_ordinate": all_y[-1].str(22),
        "positive_unordered_off_diagonal_pairs": num_pairs,
        "endpoint_ratios": [left.str(20), right.str(20)],
        "multiplier": multiplier.str(20), "P_diagonal": diag.str(22),
        "P_T_direct": direct.str(22), "P_T_rolling": rolling.str(22),
        "tail_majorant": tail.str(22),
        "finite_contribution": head.str(22),
        "tail_contribution_upper_expression": remainder.str(22),
        "total_upper_expression": upper.str(22),
    }
    if height == 20000:
        demand(head < arb(fmpq(428238013, 10**9)), "Finite sum threshold failed")
        demand(remainder < arb(fmpq(13729818, 10**9)), "Tail threshold failed")
        demand(upper < arb(fmpq(441968, 10**6)), "Main theorem threshold failed")
        report["threshold_0.441968"] = "PASS"
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--height", type=int, default=20000)
    parser.add_argument("--bits", type=int, default=128)
    parser.add_argument("--zeros", help="Write the enclosing balls and the next ordinal")
    args = parser.parse_args()
    print(json.dumps(verify(args.height, args.bits, args.zeros), indent=2))
