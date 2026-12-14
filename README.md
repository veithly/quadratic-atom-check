# quadratic-atom-check

Decide whether an element of an imaginary quadratic order is **irreducible**
(an atom). For a reducible element, get a pair of nonunit factors you can
multiply to verify the answer. The calculation uses integer arithmetic only.
It works in nonmaximal orders and does not assume unique factorization.

## Try it

Use Python 3.10 or newer. From the repository root, no installation or
third-party runtime dependencies are needed. The four positional arguments
are `t u a b`: the order has relation **w² = tw + u**, and the element is
**a + bw**. For example, in the Gaussian integers, w² = −1:

```console
$ python -m quadratic_atom_check 0 -1 3 0
irreducible (norm 9)
$ python -m quadratic_atom_check 0 -1 5 0
reducible (norm 25)
(5, 0) = (2, 1) * (2, -1)
$ python -m quadratic_atom_check 0 -1 5 0 --json
{"status": "reducible", "norm": 25, "factors": [[2, 1], [2, -1]]}
```

The last result means 5 = (2 + i)(2 − i). JSON reports `factors: null` if
there is no factor pair. All four classifications return exit status 0;
invalid arguments or a nonnegative discriminant return 2. Use `python3`
instead of `python` if needed. Optionally run `python -m pip install .` to
install the equivalent `quadratic-atom-check` console command.

## Python API

```python
from quadratic_atom_check import Order

ring = Order(t=0, u=-5)  # Z[sqrt(-5)]
z = (6, 0)
result = ring.check(z)
assert result.status == "reducible"
assert result.norm == 36
x, y = result.factors
assert ring.multiply(x, y) == z
assert ring.norm(x) > 1 and ring.norm(y) > 1

# An alternative factorization of the same element:
assert ring.multiply((1, 1), (1, -1)) == z
assert ring.conjugate((1, 1)) == (1, -1)
```

Use plain Python integers for all coefficients and two-tuples for elements.
A malformed input raises `TypeError`; `Order(t, u)` raises `ValueError` unless
Δ = t² + 4u < 0. The order is **exactly** ℤ[w], not necessarily the full
ring of integers of its fraction field. For example, `Order(0, -4)` describes
ℤ[2i], whereas `Order(0, -1)` describes ℤ[i].

`Order.check` returns a frozen `Result(status, norm, factors)`:

| Status | Meaning | Factors |
| --- | --- | --- |
| `zero` | The zero element | `None` |
| `unit` | Invertible in this order | `None` |
| `irreducible` | Nonzero nonunit with no decomposition into two nonunits | `None` |
| `reducible` | Decomposes into two nonunits | A pair of coordinate pairs |

A witness is deterministic, not a complete factorization. Its factors may
themselves be reducible. An irreducible element need not be prime.

## Why the finite search is exact

1. Conjugation sends w to t − w. Multiplying z = a + bw by its conjugate
   gives the multiplicative norm N(z) = a² + tab − ub². Because Δ < 0,
   `4N(z) = (2a + tb)² + (−Δ)b²` is positive away from zero. Units have
   norm 1 and conversely a norm-one element has its conjugate as inverse.
2. If z is a product of two nonunits and z ≠ 0, both factor norms are at
   least 2. The smaller one is at most M = ⌊√N(z)⌋. It therefore suffices
   to search for a divisor f = a + bw with 2 ≤ N(f) ≤ M.
3. Replace a factor by its negative if necessary. Search positive integers
   first, in increasing order, then rows b = 1, 2, … with (−Δ)b² ≤ 4M.
   Within each row, enumerate a in decreasing order subject to
   `|2a + tb| ≤ floor(sqrt(4M − (−Δ)b²))`. Integer square roots and floor
   division include the boundary without floating-point rounding.
4. Skip units and norms not dividing N(z). For every remaining f, compute
   z · conjugate(f). Both coordinates must be divisible by N(f), and if
   they are, dividing them gives the exact quotient in this order. Its
   norm is at least 2. If the search ends without a witness, every possible
   smaller factor has been ruled out.

The search streams candidates using a constant number of integers. For a
fixed order it visits at most O(√N(z)) candidates; the cost of integer
operations depends on operand size. This is exhaustive trial division, not
a fast method for cryptographic-size norms.

## Tests

```sh
python -m unittest discover -s tests -v
```

The suite compares 1,014 classifications in six orders against an independent
oracle that multiplies all possible nonunit factor pairs in a bounded box.
It also checks 300 constructed products, changes of basis, exact boundaries,
input errors and the command-line interface.

## License

[MIT](LICENSE)
