# SPDX-License-Identifier: MIT
"""Screen contiguous windows of a single monotone current branch."""
import math
from bisect import bisect_left, bisect_right


def screen(rows, min_points=8, min_decades=.75, min_r2=.995,
           max_rmse_mv=2., max_drift=.12):
    if (min_points < 6 or not 0 < min_decades < math.inf or not 0 < min_r2 <= 1
            or not 0 < max_rmse_mv < math.inf or not 0 <= max_drift < 1):
        raise ValueError("Invalid screening thresholds")
    if len(rows) < min_points or any(not (math.isfinite(j) and math.isfinite(v)) or j == 0
                                     for j, v in rows):
        raise ValueError("Provide enough finite points with nonzero current")
    if len({j > 0 for j, _ in rows}) != 1:
        raise ValueError("Separate anodic and cathodic branches first")
    pts = [(abs(j), v) for j, v in rows]
    if pts[0][0] > pts[-1][0]:
        pts.reverse()
    if any(b[0] <= a[0] for a, b in zip(pts, pts[1:])):
        raise ValueError("Use one monotone sweep without duplicate current magnitudes")
    x = [math.log10(j) for j, _ in pts]
    sums = [(0.,)*5]
    stops = [i for i in range(1, len(x)) if x[i]-x[i-1] > .30+1e-12] + [len(x)]
    for i, (_, v) in enumerate(pts):
        a, b = x[i]-x[0], v-pts[0][1]
        sums.append(tuple(s+t for s, t in zip(sums[-1], (a,b,a*a,b*b,a*b))))

    def line(i, j):
        # Centered regression using cumulative sums over the half-open slice.
        n = j-i
        sx, sy, xx, yy, xy = (b-a for a, b in zip(sums[i], sums[j]))
        xx -= sx*sx/n
        yy -= sy*sy/n
        xy -= sx*sy/n
        if xx <= 0 or yy <= 0 or xy == 0:
            return None
        rss = max(0., yy-xy*xy/xx)
        return xy/xx, 1-rss/yy, 1000*math.sqrt(rss/n)

    best = None
    for i in range(len(pts)-min_points+1):
        stop = stops[bisect_right(stops, i)]
        for j in range(stop, i+min_points-1, -1):
            span = x[j-1]-x[i]
            if span+1e-12 < min_decades or (best and span+1e-12 < best[0][0]):
                break
            fit = line(i, j)
            if not fit or fit[1] < min_r2 or fit[2] > max_rmse_mv:
                continue
            mid = (i+j)//2
            left, right = line(i, mid), line(mid, j)
            if not left or not right or min(left[0]*fit[0], right[0]*fit[0]) <= 0:
                continue
            drift = abs(left[0]-right[0])/abs(fit[0])
            if drift > max_drift:
                continue
            end_l = max(i+4, bisect_right(x, x[i]+.40+1e-12, i, j))
            start_r = min(j-4, bisect_left(x, x[j-1]-.40-1e-12, i, j))
            edges = (line(i, end_l), line(start_r, j))
            if not all(edges):
                continue
            edge_drift = max(abs(side[0]/fit[0]-1) for side in edges)
            if edge_drift > max_drift:
                continue
            rank = (round(span, 12), j-i, -fit[2])
            if best is None or rank > best[0]:
                best = rank, i, j, drift, edge_drift
            break
    if best is None:
        raise ValueError("No qualifying Tafel window. Inspect curvature, spacing and thresholds")
    _, i, j, drift, edge_drift = best
    return dict(window_A_cm2=[pts[i][0], pts[j-1][0]], half_slope_drift=drift,
                max_edge_slope_drift=edge_drift,
                thresholds=dict(min_points=min_points, min_decades=min_decades,
                                min_r2=min_r2, max_rmse_mV=max_rmse_mv, max_drift=max_drift))
