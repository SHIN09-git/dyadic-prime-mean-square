"""Certify the original 100-pair Gram-matrix bound with Arb ball arithmetic."""
import argparse
import json

import flint
from flint import acb, acb_mat, arb, ctx, fmpq

from cert_common import demand, get_ordinates


def gram_bound(bits):
    ctx.prec = bits
    positive = get_ordinates(100)
    g = positive + [-y for y in positive]
    m = len(g)
    a = [1 / abs(acb(arb(1) / 2, y)) for y in g]
    d = [x ** fmpq(3, 10) for x in a]
    mass = sum(((x / w) ** 2 for x, w in zip(a, d)), arb(0))
    log_two = arb(2).log()
    b = arb(0)
    matrix = acb_mat(m, m)
    for j in range(m):
        for k in range(j + 1):
            if j == k:
                kernel = acb(arb(3) / 2)
            else:
                v = g[j] - g[k]
                kernel = (4 * acb(0, v * log_two).exp() - 1) / acb(2, v)
            b += (1 if k == j else 2) * a[j] * a[k] * abs(kernel)
            entry = d[j] * kernel * d[k]
            matrix[j, k] = entry
            if k != j:
                matrix[k, j] = entry.conjugate()
    exponent = 512
    power = matrix
    for _ in range(exponent.bit_length() - 1):
        power = power * power
    trace = power.trace()
    demand(trace.imag.contains(0) and trace.real > 0, "Invalid trace enclosure")
    spectral_cap = trace.real.root(exponent)
    head_cap = mass * spectral_cap
    bound = arb(fmpq(8599, 10000)) - b + head_cap
    demand(bound < arb(fmpq(712751, 10**6)), "The 0.712751 target is not certified")
    return {
        "method": "Gram trace power",
        "precision_bits": bits,
        "python_flint": flint.__version__,
        "flint": flint.__FLINT_VERSION__,
        "positive_zeros": len(positive),
        "matrix_dimension": m,
        "trace_exponent": exponent,
        "B_S": b.str(22),
        "weight_sum": mass.str(22),
        "spectral_upper_expression": spectral_cap.str(22),
        "head_upper_expression": head_cap.str(22),
        "global_upper_expression": bound.str(22),
        "threshold_0.712751": "PASS",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bits", type=int, default=144)
    options = parser.parse_args()
    print(json.dumps(gram_bound(options.bits), indent=2))
