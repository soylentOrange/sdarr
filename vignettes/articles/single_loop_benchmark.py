"""Processing time for finding the optimum fit (chapter 6.6 in ASTM E3076).

Compares the single loop method by Kozar (2025), https://doi.org/10.1520/STP165420240028,
with the evaluation of all windows by eq. (3) of the article on the speed of sdarr.
The single loop method was implemented from the description in the paper.

usage: python single_loop_benchmark.py normalized_1.csv normalized_2.csv ...
prints the median processing time in seconds and the limits of the optimum fit
"""
import math
import sys
import time

import numpy as np


def minimum_window(samples):
    return max(math.ceil(0.2 * samples - 1e-9), 10)


def normalized_residual(x, y, m, b):
    return np.sum((y - m * x - b) ** 2) / np.sum((y - y.mean()) ** 2)


def single_loop(x, y, factor=1.05):
    """Estimated residuals for all windows with the same first point. The exact
    residual is calculated, when the estimate is lower than factor * current minimum."""
    samples, n_min = len(x), minimum_window(len(x))
    best, window = np.inf, None
    for start in range(samples - n_min + 1):
        xs, ys = x[start:], y[start:]
        n = np.arange(n_min, samples - start + 1)
        s_x, s_y, s_xy, s_xx = (np.cumsum(v)[n_min - 1:] for v in (xs, ys, xs * ys, xs * xs))
        m = (n * s_xy - s_x * s_y) / (n * s_xx - s_x * s_x)
        b = (s_y - m * s_x) / n

        # increments of both sums, the first window is calculated completely
        residual = (ys[n_min - 1:] - m * xs[n_min - 1:] - b) ** 2
        weight = (ys[n_min - 1:] - s_y / n) ** 2
        residual[0] = np.sum((ys[:n_min] - m[0] * xs[:n_min] - b[0]) ** 2)
        weight[0] = np.sum((ys[:n_min] - s_y[0] / n_min) ** 2)
        estimate = np.cumsum(residual) / np.cumsum(weight)

        if window is None:
            i = int(np.argmin(estimate))
            best = normalized_residual(xs[:n[i]], ys[:n[i]], m[i], b[i])
            window = (start, start + n[i])
        for i in np.flatnonzero(estimate < factor * best):
            exact = normalized_residual(xs[:n[i]], ys[:n[i]], m[i], b[i])
            if exact < best:
                best, window = exact, (start, start + n[i])
    return window


def closed_form(x, y):
    """Exact residuals of all windows from sums, which are cumulated once."""
    samples, n_min = len(x), minimum_window(len(x))
    x, y = x - x.mean(), y - y.mean()
    c_x, c_y, c_xx, c_yy, c_xy = (
        np.concatenate(([0.0], np.cumsum(v))) for v in (x, y, x * x, y * y, x * y))
    points = np.arange(samples + 1.0)
    best, window = np.inf, None
    for start in range(samples - n_min + 1):
        end = slice(start + n_min, samples + 1)
        n = points[n_min:samples - start + 1]
        s_x, s_y = c_x[end] - c_x[start], c_y[end] - c_y[start]
        s_xx = c_xx[end] - c_xx[start] - s_x * s_x / n
        s_yy = c_yy[end] - c_yy[start] - s_y * s_y / n
        s_xy = c_xy[end] - c_xy[start] - s_x * s_y / n
        residual = 1 - s_xy ** 2 / (s_xx * s_yy)
        i = int(np.argmin(residual))
        if residual[i] < best:
            best, window = residual[i], (start, start + n_min + i)
    return window


def median_time(function, x, y):
    times, begin = [], time.perf_counter()
    while len(times) < 5 or (time.perf_counter() - begin < 2 and len(times) < 200):
        now = time.perf_counter()
        window = function(x, y)
        times.append(time.perf_counter() - now)
    return float(np.median(times)), window


print("points,method,time,start,end")
for path in sys.argv[1:]:
    data = np.genfromtxt(path, delimiter=",", skip_header=1)
    for function in (single_loop, closed_form):
        seconds, (first, last) = median_time(function, data[:, 0], data[:, 1])
        print(f"{len(data)},{function.__name__},{seconds:.6g},{first + 1},{last}")
