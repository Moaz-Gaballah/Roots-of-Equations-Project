"""Root-finding methods on the simulated machine.  YOU WRITE THIS FILE.

Read README.md, sections 4 "Methods" and 5 "Result and errors", before starting.
Every method takes ``f`` (or ``g``) as a string or a parsed Expression and
returns a RootResult. Use Machine operations for every arithmetic step of the
method's formula, in exactly the order given in the README.
"""

from __future__ import annotations
import time

from .result import RootResult, StopReason
from .machine import Machine
from .expr import *
from .errors import *
from math import * # type: ignore

def _check_finite_real(value, name):
    """
        Arguments (otherwise `ValueError`; numbers are `int`/`float`, never `bool`):

        - starting values: finite `int`/`float` (an integer too large for a float is
        invalid; overflow while entering one → `DivergenceError`);
        - `eps`: ε_s in **percent**, finite and > 0
        - `true_root`: `None` or finite; only used for `true_sig_figs`, never rounded.
    """

    if isinstance(value, bool) or not isinstance(value, int | float):
        raise ValueError(f"{name} must be a finite int or float")
    fval = float(value)
    if not math.isfinite(fval):
        raise ValueError(f"{name} must be finite")
    return fval

def _validate(sig_figs, mode, eps, max_iter, true_root) -> tuple[Machine, float]: # type: ignore
    """
        **Every method:**

        1. Validate `sig_figs`, `mode`, `eps`, `max_iter`, `true_root` in that order.

        Arguments (otherwise `ValueError`; numbers are `int`/`float`, never `bool`):

        - `eps`: ε_s in **percent**, finite and > 0; default 0.5 × 10^(2−n) %, or
        0.001 % when `sig_figs=None`;
        - `max_iter`: positive `int`;
        - `true_root`: `None` or finite; only used for `true_sig_figs`, never rounded.
    """
    m = Machine(sig_figs, mode)

    if eps is None:
            eps_val = 0.001 if sig_figs is None else 0.5 * 10 ** (2 - sig_figs)
    else:
        eps_val = _check_finite_real(eps, "eps")
        if eps_val <= 0.0:
            raise ValueError("eps must be > 0")

    if isinstance(max_iter, bool) or not isinstance(max_iter, int) or max_iter < 1:
        raise ValueError("max_iter must be a not negative integer")

    if true_root is not None:
        _check_finite_real(true_root, "true_root")

    return m, eps_val # type: ignore

def _relative_error(x_new : float, x_old : float) -> float | None:
    """
        **For all methods:**

        - ε_a = |(x_new − x_old) / x_new| × 100, in double precision. If
        `x_new == 0`: ε_a = 0 when `x_old == 0`, else `inf`.
    """
    if x_old is None:
        return None

    if x_new == 0.0:
        return 0.0 if x_old == 0.0 else math.inf

    return abs((x_new - x_old) / x_new) * 100

def _digits(error_percent, sig_figs) -> int | None:
    """
        Significant figures, with *cap* = `sig_figs` (15 if `None`) and *E* in percent:
        digits(E) = `None` if *E* is `None`, *cap* if 0, 0 if inf, otherwise
        ⌊2 − log₁₀(2E)⌋ clamped to [0, cap].
    """
    if error_percent is None:
        return None
    cap = 15 if sig_figs is None else sig_figs
    if error_percent == 0.0:
        return cap
    if not math.isfinite(error_percent):
        return 0
    m = math.floor(2.0 - math.log10(2.0 * error_percent))
    return max(0, min(cap, m))

def _true_sig_figs(root, true_root, sig_figs) -> int | None:
    """
        `true_sig_figs` = digits(|(true_root − root) / true_root| × 100), or `None`
        without a nonzero `true_root`.
    """
    if true_root is None or true_root == 0.0:
        return None

    et = abs((true_root - root) / true_root) * 100
    return _digits(et, sig_figs) # type: ignore

def bisection(f, xl, xu, *, sig_figs=None, mode="round", eps=None, max_iter=50, true_root=None) -> RootResult:
    """xr = (xl + xu) / 2."""
    t0 = time.perf_counter()
    m, eps_val = _validate(sig_figs, mode, eps, max_iter, true_root)
    expr = f if isinstance(f, Expression) else parse(f)

    _check_finite_real(xl, "xl")
    _check_finite_real(xu, "xu")
    xl = m.enter(xl)
    xu = m.enter(xu)

    if xu <= xl:
        raise ValueError("xl must be < xu")
    
    f_xl = expr.evaluate(m, xl)
    f_xu = expr.evaluate(m, xu)

    if f_xl == 0:
        return RootResult(
            method="bisection",
            root=xl,
            iterations=0,
            ea=None,
            estimated_sig_figs=None,
            true_sig_figs=_true_sig_figs(xl, true_root, sig_figs),
            stop_reason="computed_zero",
            residual=0.0,
            steps=[],
            time_s=time.perf_counter() - t0,
        )
    if f_xu == 0:
        return RootResult(
            method="bisection",
            root=xu,
            iterations=0,
            ea=None,
            estimated_sig_figs=None,
            true_sig_figs=_true_sig_figs(xu, true_root, sig_figs),
            stop_reason="computed_zero",
            residual=0.0,
            steps=[],
            time_s=time.perf_counter() - t0,
        )
    
    if (f_xl>0) == (f_xu>0):
        raise BracketError("f(xl) and f(xu) have the same sign")
    
    steps : list[dict] = [] 
    xr_old=None
    xr = xl
    f_xr = f_xl
    ea = None
    stop_reason : StopReason = "max_iter" 

    try:
        for i in range(1, max_iter+1):

            xr=m.div(m.add(xl,xu),m.enter(2))
            f_xr=expr.evaluate(m,xr)
            ea=_relative_error(xr, xr_old)
            steps.append(
                {
                    "i": i,
                    "xl": xl,
                    "f_xl": f_xl,
                    "xu": xu,
                    "f_xu": f_xu,
                    "xr": xr,
                    "f_xr": f_xr,
                    "ea": ea,
                }
            )
            if f_xr == 0.0:
                stop_reason = "computed_zero"
                break 
            if not(xl<xr<xu):
                stop_reason = "stagnated"
                break
            if ea is not None and ea <= eps_val:
                stop_reason = "tolerance"
                break  
            if (f_xl > 0) != (f_xr > 0):
                xu, f_xu= xr, f_xr
            else:
                xl, f_xl= xr, f_xr
            xr_old=xr
    except NumCompError as exc:
        exc.steps = steps
        raise    
    return RootResult(
        method="bisection",
        root=xr,
        iterations=len(steps),
        ea=ea,
        estimated_sig_figs=None if stop_reason == "stagnated" else _digits(ea, sig_figs),
        true_sig_figs=_true_sig_figs(xr, true_root, sig_figs),
        stop_reason=stop_reason,
        residual=0.0 if stop_reason == "computed_zero" else f_xr,
        steps=steps,
        time_s=time.perf_counter() - t0,
    )


def false_position(f, xl, xu, *, sig_figs=None, mode="round", eps=None, max_iter=50, true_root=None) -> RootResult:
    """xr = xu - (f(xu) * (xl - xu)) / (f(xl) - f(xu))."""
    t0 = time.perf_counter()
    m, eps_val = _validate(sig_figs, mode, eps, max_iter, true_root)
    expr = f if isinstance(f, Expression) else parse(f)

    _check_finite_real(xl, "xl")
    _check_finite_real(xu, "xu")
    xl = m.enter(xl)
    xu = m.enter(xu)

    if xu <= xl:
        raise ValueError("xl must be < xu")
    
    f_xl = expr.evaluate(m, xl)
    f_xu = expr.evaluate(m, xu)

    if f_xl == 0:
        return RootResult(
            method="false_position",
            root=xl,
            iterations=0,
            ea=None,
            estimated_sig_figs=None,
            true_sig_figs=_true_sig_figs(xl, true_root, sig_figs),
            stop_reason="computed_zero",
            residual=0.0,
            steps=[],
            time_s=time.perf_counter() - t0,
        )
    if f_xu == 0:
        return RootResult(
            method="false_position",
            root=xu,
            iterations=0,
            ea=None,
            estimated_sig_figs=None,
            true_sig_figs=_true_sig_figs(xu, true_root, sig_figs),
            stop_reason="computed_zero",
            residual=0.0,
            steps=[],
            time_s=time.perf_counter() - t0,
        )
    
    if (f_xl>0) == (f_xu>0):
        raise BracketError("f(xl) and f(xu) have the same sign")
    
    steps : list[dict] = [] 
    xr_old=None
    xr = xl
    f_xr = f_xl
    ea = None
    stop_reason : StopReason = "max_iter" 

    try:
        for i in range(1, max_iter+1):
            xr=m.sub(xu,m.div(m.mul(f_xu, m.sub(xl,xu)),m.sub(f_xl,f_xu)))
            f_xr=expr.evaluate(m,xr)
            ea=_relative_error(xr, xr_old)
            steps.append(
                {
                    "i": i,
                    "xl": xl,
                    "f_xl": f_xl,
                    "xu": xu,
                    "f_xu": f_xu,
                    "xr": xr,
                    "f_xr": f_xr,
                    "ea": ea,
                }
            )
            if f_xr == 0.0:
                stop_reason = "computed_zero"
                break 
            if not(xl<xr<xu):
                stop_reason = "stagnated"
                break
            if ea is not None and ea <= eps_val:
                stop_reason = "tolerance"
                break  
            if (f_xl > 0) != (f_xr > 0):
                xu, f_xu= xr, f_xr
            else:
                xl, f_xl= xr, f_xr
            xr_old=xr
    except NumCompError as exc:
        exc.steps = steps
        raise    
    return RootResult(
        method="false_position",
        root=xr,
        iterations=len(steps),
        ea=ea,
        estimated_sig_figs=None if stop_reason == "stagnated" else _digits(ea, sig_figs),
        true_sig_figs=_true_sig_figs(xr, true_root, sig_figs),
        stop_reason=stop_reason,
        residual=0.0 if stop_reason == "computed_zero" else f_xr,
        steps=steps,
        time_s=time.perf_counter() - t0,
    )


def fixed_point(g, x0, *, sig_figs=None, mode="round", eps=None, max_iter=50, true_root=None) -> RootResult:
    """x_{i+1} = g(x_i)."""
    t0 = time.perf_counter()
    m, eps_val = _validate(sig_figs, mode, eps, max_iter, true_root)
    expr = g if isinstance(g, Expression) else parse(g)

    _check_finite_real(x0, "x0")
    x = m.enter(x0)

    try:
        g_prime_x0 = expr.derivative(1).evaluate(m, x)
    except NumCompError:
        g_prime_x0 = None
    
    steps: list[dict] = []
    stop_reason: StopReason = "max_iter"

    try:
        for i in range(1, max_iter + 1):
            g_x = expr.evaluate(m, x)
            ea = _relative_error(g_x, x)
            steps.append(
                {
                    "i": i,
                    "x": x,
                    "g_x": g_x,
                    "ea": ea
                }
            )


            if x == g_x:
                stop_reason = "computed_zero"
                break
            if ea is not None and ea <= eps_val:
                stop_reason = "tolerance"
                break

            x = g_x

        x = g_x
        try:
            residual = 0.0 if stop_reason == "computed_zero" else m.sub(expr.evaluate(m, x), x)
        except NumCompError:
            residual = math.nan
        
        
    except NumCompError as exc:
        exc.steps = steps
        raise

    return RootResult(
        method="fixed_point",
        root=x,
        iterations=len(steps),
        ea=ea,
        estimated_sig_figs=_digits(ea, sig_figs),
        true_sig_figs=_true_sig_figs(x, true_root, sig_figs),
        stop_reason=stop_reason,
        residual=residual,
        steps=steps,
        time_s=time.perf_counter() - t0,
        g_prime_x0=g_prime_x0
    )
    


def newton(f, x0, *, sig_figs=None, mode="round", eps=None, max_iter=50, true_root=None) -> RootResult:
    """x_{i+1} = x_i - f(x_i) / f'(x_i)."""
    t0 = time.perf_counter()
    m, eps_val = _validate(sig_figs, mode, eps, max_iter, true_root)
    expr = f if isinstance(f, Expression) else parse(f)
    df = expr.derivative(1)
    
    _check_finite_real(x0, "x0")
    x = m.enter(x0)

    f_x = expr.evaluate(m, x)
    if  f_x == 0:
        return RootResult(
                method="newton",
                root=x,
                iterations=0,
                ea = None,
                estimated_sig_figs=None,
                true_sig_figs=_true_sig_figs(x, true_root, sig_figs),
                stop_reason="computed_zero",
                residual=0.0,
                steps=[],
                time_s=time.perf_counter() - t0
                )
     # type: ignore

    steps : list[dict] = [] # type: ignore
    x_next = x
    f_next = f_x
    ea = None
    stop_reason : StopReason = "max_iter" 
    try:
        for i in range(1, max_iter + 1):
            df_x = df.evaluate(m, x)
            if df_x == 0:
                raise ZeroDerivativeError("f'(0) = 0 can't divide by zero")
            
            x_next = m.sub(x, m.div(f_x, df_x))
            f_next = expr.evaluate(m, x_next)
            ea = _relative_error(x_next, x)

            steps.append(
                {
                    "i": i,
                    "x": x,
                    "f_x": f_x,
                    "df_x": df_x,
                    "x_next": x_next,
                    "ea": ea,
                }
            )
            
            if f_next == 0.0:
                stop_reason = "computed_zero"
                break 
            if x_next == x:
                stop_reason = "stagnated"
                break
            if ea is not None and ea <= eps_val: # type: ignore
                stop_reason = "tolerance"
                break  

            x, f_x = x_next, f_next
        
    except NumCompError as exc:
        exc.steps = steps
        raise


    return RootResult(
        method="newton",
        root=x_next,
        iterations=len(steps),
        ea=ea,
        estimated_sig_figs=None if stop_reason == "stagnated" else _digits(ea, sig_figs),
        true_sig_figs=_true_sig_figs(x_next, true_root, sig_figs),
        stop_reason=stop_reason,
        residual=0.0 if stop_reason == "computed_zero" else f_next,
        steps=steps,
        time_s=time.perf_counter() - t0,
    )

def modified_newton(f, x0, *, sig_figs=None, mode="round", eps=None, max_iter=50, true_root=None) -> RootResult:
    """x_{i+1} = x_i - (f f') / (f' f' - f f'')."""
    t0 = time.perf_counter()
    m, eps_val = _validate(sig_figs, mode, eps, max_iter, true_root)
    expr = f if isinstance(f, Expression) else parse(f)
    df = expr.derivative(1)
    d2f = expr.derivative(2)

    _check_finite_real(x0, "x0")
    x = m.enter(x0)

    f_x = expr.evaluate(m, x)
    if  f_x == 0:
        return RootResult(
                method="modified_newton",
                root=x,
                iterations=0,
                ea = None,
                estimated_sig_figs=None,
                true_sig_figs=_true_sig_figs(x, true_root, sig_figs),
                stop_reason="computed_zero",
                residual=0.0,
                steps=[],
                time_s=time.perf_counter() - t0
                )
        # type: ignore

    steps : list[dict] = [] # type: ignore
    x_next = x
    f_next = f_x
    ea = None
    stop_reason : StopReason = "max_iter" 
    try:
        for i in range(1, max_iter + 1):
            df_x = df.evaluate(m, x)
            d2f_x = d2f.evaluate(m, x)
            numerator = m.mul(f_x, df_x)
            denominator = m.sub(m.mul(df_x, df_x), m.mul(f_x, d2f_x))
            

            if denominator == 0:
                raise ZeroDerivativeError("can't divide by zero the denominator is zero")
            
            x_next = m.sub(x, m.div(numerator, denominator))
            f_next = expr.evaluate(m, x_next)
            ea = _relative_error(x_next, x)

            steps.append(
                {
                    "i": i,
                    "x": x,
                    "f_x": f_x,
                    "df_x": df_x,
                    "d2f_x": d2f_x,
                    "x_next": x_next,
                    "ea": ea,
                }
            )
            
            if f_next == 0.0:
                stop_reason = "computed_zero"
                break 
            if x_next == x:
                stop_reason = "stagnated"
                break
            if ea is not None and ea <= eps_val: # type: ignore
                stop_reason = "tolerance"
                break  

            x, f_x = x_next, f_next
        
    except NumCompError as exc:
        exc.steps = steps
        raise


    return RootResult(
        method="modified_newton",
        root=x_next,
        iterations=len(steps),
        ea=ea,
        estimated_sig_figs=None if stop_reason == "stagnated" else _digits(ea, sig_figs),
        true_sig_figs=_true_sig_figs(x_next, true_root, sig_figs),
        stop_reason=stop_reason,
        residual=0.0 if stop_reason == "computed_zero" else f_next,
        steps=steps,
        time_s=time.perf_counter() - t0,
    )


def secant(f, x0, x1, *, sig_figs=None, mode="round", eps=None, max_iter=50, true_root=None) -> RootResult:
    """x_{i+1} = x_i - (f(x_i) * (x_{i-1} - x_i)) / (f(x_{i-1}) - f(x_i))."""
    t0 = time.perf_counter()
    m, eps_val = _validate(sig_figs, mode, eps, max_iter, true_root)
    expr = f if isinstance(f, Expression) else parse(f)

    _check_finite_real(x0, "x0")
    _check_finite_real(x1, "x1")
    x_prev = m.enter(x0)
    x = m.enter(x1)

    f_prev = expr.evaluate(m, x_prev)
    f_x = expr.evaluate(m, x)

    if f_x == 0:
        return RootResult(
            method="secant",
            root=x,
            iterations=0,
            ea=None,
            estimated_sig_figs=None,
            true_sig_figs=_true_sig_figs(x, true_root, sig_figs),
            stop_reason="computed_zero",
            residual=0.0,
            steps=[],
            time_s=time.perf_counter() - t0,
        )
    if f_prev == 0:
        return RootResult(
            method="secant",
            root=x_prev,
            iterations=0,
            ea=None,
            estimated_sig_figs=None,
            true_sig_figs=_true_sig_figs(x_prev, true_root, sig_figs),
            stop_reason="computed_zero",
            residual=0.0,
            steps=[],
            time_s=time.perf_counter() - t0,
        )

    steps: list[dict] = []
    x_next = x
    f_next = f_x
    ea = None
    stop_reason: StopReason = "max_iter"

    try:
        for i in range(1, max_iter + 1):
            denominator = m.sub(f_prev, f_x)
            if denominator == 0:
                raise ZeroDerivativeError(
                    f"f(x_prev) = f(x) = {f_x}: the secant is horizontal"
                )

            difference = m.sub(x_prev, x)
            numerator = m.mul(f_x, difference)
            x_next = m.sub(x, m.div(numerator, denominator))
            f_next = expr.evaluate(m, x_next)
            ea = _relative_error(x_next, x)

            steps.append({
                "i": i,
                "x_prev": x_prev,
                "x": x,
                "f_prev": f_prev,
                "f_x": f_x,
                "x_next": x_next,
                "ea": ea,
            })

            if f_next == 0:
                stop_reason = "computed_zero"
                break
            if x_next == x:
                stop_reason = "stagnated"
                break
            if ea is not None and ea <= eps_val:
                stop_reason = "tolerance"
                break

            x_prev, f_prev = x, f_x
            x, f_x = x_next, f_next

    except NumCompError as exc:
        exc.steps = steps
        raise

    return RootResult(
        method="secant",
        root=x_next,
        iterations=len(steps),
        ea=ea,
        estimated_sig_figs=None if stop_reason == "stagnated" else _digits(ea, sig_figs),
        true_sig_figs=_true_sig_figs(x_next, true_root, sig_figs),
        stop_reason=stop_reason,
        residual=0.0 if stop_reason == "computed_zero" else f_next,
        steps=steps,
        time_s=time.perf_counter() - t0,
    )
