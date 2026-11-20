"""Plot f(x), or g(x) against y = x, to pick initial guesses.  YOU WRITE THIS FILE.

Use matplotlib (numpy is allowed here). Not autograded; the figures go in your report.
"""


import numpy as np
import matplotlib.pyplot as plt
from __future__ import annotations

from pathlib import Path

from .machine import Machine
from .expr import parse, Expression

def plot(expr, a: float, b: float, path, *, fixed_point: bool = False, points: int = 400) -> Path:
    """Save a PNG of expr on [a, b] to ``path`` and return it as a Path.

    fixed_point=False: draw f(x) and the x-axis.
    fixed_point=True:  draw g(x) and the line y = x.
    Evaluate with Machine(None) (double precision); leave gaps where expr is undefined.
    """
    if a >= b or points < 2:
        raise ValueError

    if isinstance(expr, str):
           expr = parse(expr)

    m = Machine(sig_figs=None)
    x_vals = np.linspace(a, b, points)
    y_vals = []

    for x in x_vals:
        try:
            mach_x = m.enter(float(x))
            y = expr.evaluate(m, mach_x)
            y_vals.append(float(y))
        except Exception:
            y_vals.append(np.nan)

    fig, ax = plt.subplots()

    ax.plot(x_vals, y_vals, color='blue', label='g(x)' if fixed_point else 'f(x)')

    if fixed_point:
        ax.plot(x_vals, x_vals, color='red', linestyle='--', label='y = x')
    else:
        ax.axhline(0, color='black', linewidth=1, label='y = 0')

    ax.set_xlim(a, b)
    ax.set_xlabel('x')
    ax.set_ylabel('y')
    ax.grid(True)
    ax.legend()

    out_path = Path(path)
    fig.savefig(out_path, bbox_inches='tight')
    plt.close(fig)

    return out_path
