# Carry-free Circulant

Exact cyclic convolution powers and weighted closed-walk moments on a finite
cycle, using Python integers rather than floating-point FFT or multiple
modular transforms. Standard library only; MIT.

    >>> from carry_free_circulant import cyclic_power, closed_walks
    >>> cyclic_power([1, 1, 0], 3)
    (2, 3, 3)
    >>> closed_walks([0, 1, 0, 1], 2)
    8

For a length-m array, pack nonnegative coefficients as digits in a power-of-two
base that exceeds the total coefficient mass of the result. Exponentiating
modulo base**m − 1 folds indices cyclically. The coefficients cannot carry, and
the spare width avoids the all-maximal-digits representation of the modulus.
This is an exact coefficient identity, not a numerical spectral estimate.
The output and packing take space proportional to m times the digit width;
for very large orders or sparse wide cycles a specialized alternative may
be better. Negative weights are deliberately unsupported.

Run `python -m unittest -v` and `python -m doctest README.md carry_free_circulant.py`.
