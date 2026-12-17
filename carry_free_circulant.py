"""Exact cyclic convolution powers of nonnegative integer sequences."""
from operator import index


def cyclic_power(values, exponent):
    """Return the coefficients of a(z)**exponent modulo z**m - 1.

    For a nonempty sequence of length m, compute an exact carry-free
    Kronecker substitution, then reduce the packed integer modulo base**m-1.

    >>> cyclic_power([1, 1, 0], 3)
    (2, 3, 3)
    >>> cyclic_power([7], 4)
    (2401,)
    """
    a = tuple(map(index, values))
    r = index(exponent)
    if not a or r < 0 or any(x < 0 for x in a):
        raise ValueError("need a nonempty nonnegative integer sequence and exponent")
    m = len(a)
    if r == 0:
        return (1,) + (0,) * (m - 1)
    mass = sum(a)
    if not mass:
        return (0,) * m
    # Total coefficient mass bounds every reduced coefficient. A spare bit
    # also precludes the all-maximal-digit representation of the modulus.
    width = (r * mass.bit_length() + 1 + 7) // 8
    packed = int.from_bytes(b"".join(x.to_bytes(width, "little") for x in a), "little")
    modulus = (1 << (8 * width * m)) - 1
    data = pow(packed, r, modulus).to_bytes(width * m, "little")
    return tuple(int.from_bytes(data[i : i + width], "little")
                 for i in range(0, len(data), width))


def closed_walks(values, length):
    """Count weighted closed walks summed across vertices of a circulant.

    >>> closed_walks([0, 1, 0, 1], 2)
    8
    >>> closed_walks([0, 1, 0, 1], 3)
    0
    """
    counts = cyclic_power(values, length)
    return len(counts) * counts[0]
