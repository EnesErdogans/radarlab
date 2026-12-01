"""mulberry32 PRNG, bit-exact port of ``web/src/sim/rng.ts`` (docs/design/3d.md §1.10, D7).

Every random per-target parameter (rotor phases, gait phase, flap phase, wheel angles) comes
from ``Mulberry32(seed)`` in the draw order documented per class (3d.md §2.8), so Python and
TypeScript produce identical numbers.
"""
from __future__ import annotations

_M32 = 0xFFFFFFFF


def _mul32(a: int, b: int) -> int:
    return (a * b) & _M32


class Mulberry32:
    """Uniform draws in [0, 1) with 32-bit state (``Math.imul`` semantics)."""

    def __init__(self, seed: int) -> None:
        self.a = int(seed) & _M32

    def next(self) -> float:
        self.a = (self.a + 0x6D2B79F5) & _M32
        t = self.a
        t = _mul32(t ^ (t >> 15), t | 1)
        t = t ^ ((t + _mul32(t ^ (t >> 7), t | 61)) & _M32)
        return ((t ^ (t >> 14)) & _M32) / 4294967296.0

    __call__ = next

    def draws(self, n: int) -> list[float]:
        return [self.next() for _ in range(n)]


def mulberry32(seed: int) -> Mulberry32:
    return Mulberry32(seed)
