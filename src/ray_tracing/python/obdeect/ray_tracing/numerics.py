"""Numerical helpers of the optical-model core: interpolation coefficients of 1-D tables.

The coefficients are normalized-interval cubic polynomials in the offset from the left knot of
each interval. Scheme codes (kept from the table-file convention, so that the importers can pass
them through unchanged):

- 0, 1: no coefficients; the caller uses its own interpolation.
- 2: piecewise quadratic through neighbouring knots, blended to be continuous at each knot.
- 3: natural cubic spline (zero second derivative at both ends).
- 4: cubic spline with the end first derivatives set to the end secants.

Fewer than three knots give linear pieces for every scheme; three knots with schemes 3 and 4
fall back to scheme 2. The coefficients are computed in double precision, once per table, and
are not evaluated per photon by this module.
"""


def _polynomial_product(first, second):
    result = [0.0] * (len(first) + len(second) - 1)
    for i, a in enumerate(first):
        for j, b in enumerate(second):
            result[i + j] += a * b
    return result


def _quadratic(x, values, origin, width):
    result = [0.0] * 3
    for i in range(3):
        polynomial = [values[i]]
        for j in range(3):
            if i != j:
                polynomial = _polynomial_product(
                    polynomial, [(origin - x[j]) / (x[i] - x[j]), width / (x[i] - x[j])]
                )
        for j, coefficient in enumerate(polynomial):
            result[j] += coefficient
    return result


def interval_coefficients(axis, values, scheme):
    """Normalized-interval cubic coefficients, resolved once before native tracing."""
    if scheme in (0, 1):
        return []
    count = len(axis)
    if count < 3:
        return [[a, b - a, 0.0, 0.0] for a, b in zip(values, values[1:])]
    if scheme == 2:
        coefficients = []
        for i in range(count - 1):
            left = max(0, i - 1)
            right = min(i, count - 3)
            width = axis[i + 1] - axis[i]
            a = _quadratic(axis[left : left + 3], values[left : left + 3], axis[i], width)
            b = _quadratic(axis[right : right + 3], values[right : right + 3], axis[i], width)
            coefficients.append([a[0], a[1] + b[0] - a[0], a[2] + b[1] - a[1], b[2] - a[2]])
        return coefficients
    # A cubic spline needs at least four knots; with three, use the piecewise quadratic.
    if count < 4:
        return interval_coefficients(axis, values, 2)
    widths = [b - a for a, b in zip(axis, axis[1:])]
    rhs = [0.0] * count
    for i in range(1, count - 1):
        rhs[i] = 3 * (
            (values[i + 1] - values[i]) / widths[i] - (values[i] - values[i - 1]) / widths[i - 1]
        )
    diagonal, upper, solution = [0.0] * count, [0.0] * count, [0.0] * count
    if scheme == 4:
        rhs[0] = 3 * (values[1] - values[0]) / widths[0]
        rhs[-1] = -3 * (values[-1] - values[-2]) / widths[-1]
        diagonal[0], upper[0] = 2 * widths[0], 0.5
        solution[0] = rhs[0] / diagonal[0]
    else:
        diagonal[0] = 1.0
    for i in range(1, count - 1):
        diagonal[i] = 2 * (axis[i + 1] - axis[i - 1]) - widths[i - 1] * upper[i - 1]
        upper[i] = widths[i] / diagonal[i]
        solution[i] = (rhs[i] - widths[i - 1] * solution[i - 1]) / diagonal[i]
    second = [0.0] * count
    if scheme == 4:
        diagonal[-1] = widths[-1] * (2 - upper[-2])
        solution[-1] = (rhs[-1] - widths[-1] * solution[-2]) / diagonal[-1]
        second[-1] = solution[-1]
    coefficients = [None] * (count - 1)
    for i in range(count - 2, -1, -1):
        second[i] = solution[i] - upper[i] * second[i + 1]
        slope = (values[i + 1] - values[i]) / widths[i] - widths[i] * (
            second[i + 1] + 2 * second[i]
        ) / 3
        third = (second[i + 1] - second[i]) / (3 * widths[i])
        coefficients[i] = [
            values[i],
            slope * widths[i],
            second[i] * widths[i] ** 2,
            third * widths[i] ** 3,
        ]
    return coefficients
