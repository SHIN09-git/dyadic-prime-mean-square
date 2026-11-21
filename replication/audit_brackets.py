"""Second route: certify rational brackets by Hardy-Z signs and recompute the sum.
Only the centers in the supplied TSV are hints. Its stated radii are not trusted.
"""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import flint
from flint import acb, arb, ctx, fmpq


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def hardy_sign(t, log_pi):
    half_t = t / 2
    theta = acb(fmpq(1, 4), half_t).lgamma().imag - half_t * log_pi
    value = acb(0, theta).exp() * acb(fmpq(1, 2), t).zeta()
    require(value.imag.contains(0), "Hardy Z not enclosed on the real line")
    if value.real > 0:
        return 1
    if value.real < 0:
        return -1
    raise ArithmeticError("Endpoint sign unresolved")


def verify_file(path, bits):
    ctx.prec = bits
    cutoff = 20000
    scale = 10 ** 10
    lines = Path(path).read_text(encoding="ascii").splitlines()
    rows = [line.split("\t") for line in lines if line and not line.startswith("#")]
    count = len(rows) - 1
    require(count == 22491 and arb(cutoff).zeta_nzeros() == count,
            "Certified count at the cutoff differs from number of brackets")
    log_pi = arb.pi().log()
    ordinates = []
    previous_top = 0
    grid_hash = sha256()
    for j, (index, seed) in enumerate(rows):
        require(int(index) == j + 1, "Indices must be consecutive")
        lower_grid = (arb(seed).mid() * scale).floor().unique_fmpz()
        require(lower_grid is not None, "Ambiguous grid index")
        m = int(lower_grid)
        center = Fraction(seed.split()[0].lstrip("["))
        exact_index = (center.numerator * scale) // center.denominator
        require(m == exact_index, f"Exact certificate grid differs at index {index}")
        grid_hash.update(f"{m - 1}\n".encode("ascii"))
        left, right = arb(fmpq(m - 1, scale)), arb(fmpq(m + 2, scale))
        require(m - 1 > previous_top, "Brackets overlap")
        previous_top = m + 2
        require(hardy_sign(left, log_pi) * hardy_sign(right, log_pi) == -1,
                f"Hardy-Z signs failed at index {index}")
        if j < count:
            require(right < cutoff, "Unexpected zero above cutoff")
            ordinates.append(left.union(right))
        else:
            require(left > cutoff, "Next bracket not above cutoff")
    require(ordinates[0] > 3, "Opposite-sign pairs cannot be dropped")
    weights = [(g * g + fmpq(1, 4)).rsqrt() for g in ordinates]
    # Sum outwards in increasing j, checking both signs without a rolling sum.
    paired = 2 * sum((w ** 2 for w in weights), arb(0))
    pairs = 0
    width = 6
    for i, g in enumerate(ordinates):
        for j in range(i + 1, count):
            distance = ordinates[j] - g
            if distance > width:
                break
            require(distance < width, "Difference straddles Fourier support")
            paired += 4 * weights[i] * weights[j] * (1 - distance / width)
            pairs += 1
    T = arb(cutoff)
    L = T.log()
    pi = arb.pi()
    two_A = arb(fmpq(14, 25))
    sum_log = (L * L - L) / (2 * pi * T)
    sum_one = L / (2 * pi * T)
    tail = 4 * ((arb(6) / (4 * pi) + two_A) * sum_log
                + two_A * (2 * pi).log() * sum_one) / (1 - width / T)
    upper = (arb(27) * pi / 20) * (paired + tail)
    require(upper < arb(fmpq(441968, 10**6)), "Directed bound failed")
    return {
        "method": "Hardy-Z sign change on disjoint rational brackets",
        "python_flint": flint.__version__, "flint": flint.__FLINT_VERSION__,
        "precision_bits": bits, "grid_denominator": scale, "bracket_grid_steps": 3,
        "T": cutoff, "N_T": count, "disjoint_sign_changes_including_next": len(rows),
        "matched_exact_grid_indices": len(rows),
        "lower_grid_indices_sha256_including_next": grid_hash.hexdigest(),
        "positive_unordered_off_diagonal_pairs": pairs,
        "P_T_independent": paired.str(17),
        "total_upper_expression": upper.str(17),
        "threshold_0.441968": "PASS",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("zeros_tsv")
    parser.add_argument("--bits", type=int, default=128)
    args = parser.parse_args()
    print(json.dumps(verify_file(args.zeros_tsv, args.bits), indent=2))
