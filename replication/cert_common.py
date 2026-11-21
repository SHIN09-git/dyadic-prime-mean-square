"""Shared assertions and certified zeta-zero isolation for the two verifiers."""
from flint import acb, arb


def demand(condition, message):
    if not condition:
        raise ArithmeticError(message)


def get_ordinates(count):
    zeros = acb.zeta_zeros(1, count)
    half = arb(1) / 2
    previous = arb(0)
    ordinates = []
    for zero in zeros:
        demand(zero.real == half and previous < zero.imag,
               "Critical-line location or disjoint ordering unresolved")
        previous = zero.imag
        ordinates.append(previous)
    return ordinates
