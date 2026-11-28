"""Simulated n-significant-figure decimal machine.  YOU WRITE THIS FILE.

Read README.md, section 2 "The machine", before starting.
Rules: no `decimal`, no built-in `round()`, no `Fraction.__round__`.
`fractions.Fraction` and `math` are allowed.
"""

from __future__ import annotations

from fractions import Fraction
import math

from .errors import DivergenceError  # noqa: F401  (you will raise it)

MODES = ("round", "chop")
MAX_SIG_FIGS = 12

def to_fraction(value: int | float | Fraction) -> Fraction:

    if isinstance(value, bool) or not isinstance(value, (int, float, Fraction)):
            raise ValueError("value must be of type (int, float, Fraction)")

    if isinstance(value, float): # only float can be inf or nan
        if math.isnan(value) or math.isinf(value):
            raise DivergenceError("value is inf or nan")
        return Fraction(repr(float(value)))
    return Fraction(value)


def param_check(n: int | None, mode: str) -> None:

    if n is not None:
        if isinstance(n, bool) or not isinstance(n, int) or not (1 <= n <= MAX_SIG_FIGS):
            raise ValueError(f"n must be an int in [1, {MAX_SIG_FIGS}] or None")
    if not isinstance(mode, str) or mode not in MODES:
        raise ValueError("mode must be 'round' or 'chop'")


def round_sig(value: float, n: int | None, mode: str = "round") -> float:
    """Round ``value`` to ``n`` significant figures.

    mode "round": half away from zero (2.675 -> 2.68, -2.5 -> -3 at n=1).
    mode "chop":  toward zero (3.1415926535 -> 3.141592 at n=7).
    n None: no decimal rounding, just convert to float (inputs are still
    validated and the result is never -0.0). Raise ValueError for bad n / mode,
    DivergenceError for inf / nan or a result too large for a float.
    """

    # n, mode check
    param_check(n, mode)


    # the formula to deal with the n digits = 10^(n-1-e) 
    e = 0

    # value check and fraction conversion
    q = to_fraction(value)

    if n is None or q == 0:
        try:
            res = float(q)
        except OverflowError:
            raise DivergenceError("result is too large for float")
        return 0.0 if res == 0.0 else res  # handle -0.0 error 


    dummy = abs(q)

    if dummy >= 10:
        while dummy >= 10:
            e +=1
            dummy /= 10
    elif dummy < 1:
        while dummy < 1:
            e -=1
            dummy *= 10

    multiplier = Fraction(10) ** (n - 1 - e) 

    shifted = abs(q) * multiplier  
    decimal_part = shifted % 1
    whole = int(shifted)  # the whole number 

    if decimal_part >= Fraction(1, 2) and mode == "round":
        whole += 1

    output = Fraction(whole) / multiplier

    if q < 0:
        output = -output

    try:
        res = float(output)
    except OverflowError:
        raise DivergenceError("result is large for float") 

    return 0.0 if res == 0.0 else res

class Machine:
    """Every method returns a float holding an exact n-digit decimal."""

    _CALL = {
        "exp": math.exp,
        "sin": math.sin,
        "cos": math.cos,
        "tan": math.tan,
        "ln": math.log,
        "sqrt": math.sqrt,
    }

    def __init__(self, sig_figs: int | None = None, mode: str = "round"):
        param_check(sig_figs, mode)
        self.sig_figs = sig_figs
        self.mode = mode

    def enter(self, value: int | float | Fraction) -> float:
        """Store an input number (literal, constant, initial guess): one rounding."""
        return round_sig(value, self.sig_figs, self.mode)

    def add(self, a: float, b: float) -> float:

        q_a = to_fraction(a)
        q_b = to_fraction(b)

        if self.sig_figs is None:
            try:
                x = float(q_a)
                y = float(q_b)
            except OverflowError:
                raise DivergenceError("operand too large for float")
            r = x + y
            if math.isinf(r) or math.isnan(r):
                raise DivergenceError("result is inf or nan")
            return 0.0 if r == 0.0 else r

        return round_sig(q_a + q_b, self.sig_figs, self.mode)

    def sub(self, a: float, b: float) -> float:

        q_a = to_fraction(a)
        q_b = to_fraction(b)

        if self.sig_figs is None:
            try:
                x = float(q_a)
                y = float(q_b)
            except OverflowError:
                raise DivergenceError("operand too large for float")
            r = x - y
            if math.isinf(r) or math.isnan(r):
                raise DivergenceError("result is inf or nan")
            return 0.0 if r == 0.0 else r
        
        
        return round_sig(q_a - q_b, self.sig_figs, self.mode)

    def mul(self, a: float, b: float) -> float:

        q_a = to_fraction(a)
        q_b = to_fraction(b)

        if self.sig_figs is None:
            try:
                x = float(q_a)
                y = float(q_b)
            except OverflowError:
                raise DivergenceError("operand too large for float")
            
            r = x * y
            if math.isinf(r) or math.isnan(r):
                raise DivergenceError("result is inf or nan")
            return 0.0 if r == 0.0 else r
        
        
        return round_sig(q_a * q_b, self.sig_figs, self.mode)

    def div(self, a: float, b: float) -> float:
        """Raise ZeroDivisionError when b == 0."""

        q_a = to_fraction(a)
        q_b = to_fraction(b)

        if q_b == 0:
            raise ZeroDivisionError
        
        if self.sig_figs is None:
            try:
                x = float(q_a)
                y = float(q_b)
            except OverflowError:
                raise DivergenceError("operand too large for float")
            r = x / y
            if math.isinf(r) or math.isnan(r):
                raise DivergenceError("result is inf or nan")
            return 0.0 if r == 0.0 else r

        
        return round_sig(q_a / q_b, self.sig_figs, self.mode)

    def pow_int(self, a: float, k: int) -> float:
        """a**k by repeated multiplication from the left, rounding each product.
        k == 0 -> 1; k < 0 -> one rounded reciprocal of a**(-k)."""
        if isinstance(k, bool) or not isinstance(k, int):
            raise ValueError("k must be an int")

        q = to_fraction(a)

        if k == 0:
            return self.enter(1)

        if k < 0:
            reciprocal = self.pow_int(a, -k)
            return self.div(self.enter(1), reciprocal)

        try:
            res = float(q)
        except OverflowError:
            raise DivergenceError("a is too large for a float")

        for _ in range(k - 1):
            res = self.mul(res, a)
        return res


    def call(self, name: str, a: float) -> float:
        """exp, sin, cos, tan, ln, sqrt: computed with `math` in double, then
        rounded once. Let math's ValueError (domain error) propagate; turn
        overflow into DivergenceError."""

        if name not in self._CALL:
            raise ValueError(f"Unknown function")


        try:
            val = float(to_fraction(a))
        except OverflowError:
            raise DivergenceError("argument too large for float")
        
        try:
            from_math = self._CALL[name](val)
        except OverflowError:
            raise DivergenceError("result is too large")

        return self.enter(from_math)
