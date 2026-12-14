"""Exact atom tests in imaginary quadratic orders, with factor witnesses."""

from dataclasses import dataclass
from math import isqrt
from typing import Iterator, Literal

__all__ = ["Element", "Order", "Result"]

Element = tuple[int, int]


def _integer(value: int) -> None:
    if type(value) is not int:
        raise TypeError("coefficients must be plain Python integers")


def _validate(z: Element) -> None:
    if not isinstance(z, tuple) or len(z) != 2:
        raise TypeError("an element must be a pair (a, b)")
    _integer(z[0])
    _integer(z[1])


@dataclass(frozen=True, slots=True)
class Result:
    """A classification with a nontrivial factor pair exactly when reducible."""

    status: Literal["zero", "unit", "irreducible", "reducible"]
    norm: int
    factors: tuple[Element, Element] | None = None


@dataclass(frozen=True, slots=True)
class Order:
    """The order Z[w] with w*w = t*w + u; (a, b) denotes a + b*w."""

    t: int
    u: int

    def __post_init__(self) -> None:
        _integer(self.t)
        _integer(self.u)
        if self.discriminant >= 0:
            raise ValueError("expected a negative discriminant t^2 + 4u")

    @property
    def discriminant(self) -> int:
        return self.t * self.t + 4 * self.u

    def norm(self, z: Element) -> int:
        """Compute z times its conjugate, as a rational integer."""
        _validate(z)
        a, b = z
        return a * a + self.t * a * b - self.u * b * b

    def conjugate(self, z: Element) -> Element:
        """Return the image of z under w -> t - w."""
        _validate(z)
        a, b = z
        return a + self.t * b, -b

    def multiply(self, x: Element, y: Element) -> Element:
        """Multiply two coordinate pairs and reduce w^2."""
        _validate(x)
        _validate(y)
        a, b = x
        c, d = y
        return a * c + self.u * b * d, a * d + b * c + self.t * b * d

    def _candidates(self, limit: int) -> Iterator[Element]:
        # One representative per sign: b > 0, or b = 0 and a > 0.
        for a in range(2, isqrt(limit) + 1):
            yield a, 0

        D = -self.discriminant
        for b in range(1, isqrt(4 * limit // D) + 1):
            # |2a + tb| <= r. Python // rounds down even for negative inputs.
            r = isqrt(4 * limit - D * b * b)
            lo = -((r + self.t * b) // 2)
            hi = (r - self.t * b) // 2
            for a in range(hi, lo - 1, -1):
                yield a, b

    def check(self, z: Element) -> Result:
        """Classify z, returning the first exact nonunit factor pair if any."""
        n = self.norm(z)
        if n == 0:
            return Result("zero", n)
        if n == 1:
            return Result("unit", n)

        for f in self._candidates(isqrt(n)):
            m = self.norm(f)
            if m == 1 or n % m:
                continue
            # z / f is integral in this order iff both remainders vanish.
            c, d = self.multiply(z, self.conjugate(f))
            if c % m == 0 and d % m == 0:
                return Result("reducible", n, (f, (c // m, d // m)))
        return Result("irreducible", n)
