"""Joint interval bounds sharing the same Heston parameter displacement."""
from math import cos, pi, sin

from mpmath import iv
import numpy as np

from .box_confidence import target_bounds
from .interval_pricing import _endpoints, real


def _linear_form(rows, centers, displacement, errors, weights):
    """Outward enclosure of a linear combination of mean-value forms."""
    center = sum(w*c for w, c in zip(weights, centers))
    terms = [sum(w*g for w, g in zip(weights, column))*dx
             for column, dx in zip(zip(*rows), displacement)]
    radius = sum(abs(w)*e for w, e in zip(weights, errors)).b
    return center + sum(terms) + iv.mpf([-radius, radius]), terms


def _mid(x):
    lo, hi = _endpoints(x)
    return (lo + hi) / 2


def joint_bounds(box, prices, observations, sigma, cutoff, *, suggest_split=False):
    """Return squared-residual lower bound and feasible target enclosure."""
    center = prices[0]["center_parameters"]
    if any(p["center_parameters"] != center for p in prices):
        raise ValueError("Centered quadratures must share a parameter midpoint")
    displacement = [real(list(pair)) - real(x) for pair, x in zip(box, center)]
    rows = [[iv.mpf(g) / real(sigma) for g in p["quadrature_gradient_intervals"]]
            for p in prices]
    centers = [(iv.mpf(p["center_quadrature_interval"]) - real(y)) / real(sigma)
               for p, y in zip(prices, observations)]
    errors = [iv.mpf(p["analytic_error_upper"]) / real(sigma) for p in prices]
    jacobian = np.array([[_mid(g) for g in row] for row in rows])
    directions = [(cos(j*pi/16), sin(j*pi/16)) for j in range(16)]
    directions.extend((-b, a) for a, b in jacobian.T if a or b)
    lower = iv.mpf(0)
    for direction in directions:
        weights = list(map(real, direction))
        projection, _ = _linear_form(rows, centers, displacement, errors, weights)
        gap = max(projection.a, -projection.b, iv.mpf(0))
        lower = max(lower, (gap**2 / sum(w**2 for w in weights)).a)

    v, k, theta, _, _ = [real(list(pair)) for pair in box]
    # g decreases and g' increases, by differentiating the integral for g.
    def g_at(x):
        return (1 - iv.exp(-x)) / x

    def dg_at(x):
        return ((x + 1)*iv.exp(-x) - 1) / x**2

    g = iv.mpf([g_at(k.b).a, g_at(k.a).b])
    dg = iv.mpf([dg_at(k.a).a, dg_at(k.b).b])
    target_gradient = [g, (v-theta)*dg, 1-g, iv.mpf(0), iv.mpf(0)]
    a, b = target_bounds([(x, x) for x in center])
    target_center = iv.mpf([a, b])
    domain_lo, domain_hi = target_bounds(box)
    best_width = np.inf
    split_axis = None
    grad_mid = np.array(list(map(_mid, target_gradient)))
    widths = np.array([float(b)-float(a) for a, b in box])
    candidates = []
    try:
        candidates.append(np.linalg.lstsq(widths[:, None]*jacobian.T,
                                           widths*grad_mid, rcond=None)[0])
    except np.linalg.LinAlgError:
        pass
    try:
        candidates.append(np.linalg.solve(jacobian[:, [0, 2]].T, grad_mid[[0, 2]]))
    except np.linalg.LinAlgError:
        pass
    for candidate in candidates:
        if not np.isfinite(candidate).all():
            continue
        weights = [-real(x) for x in candidate]
        form, terms = _linear_form(rows + [target_gradient], centers + [target_center],
                                   displacement, errors + [iv.mpf(0)], weights + [iv.mpf(1)])
        allowance = iv.sqrt(cutoff*sum(w**2 for w in weights)).b
        lo, hi = _endpoints(form + iv.mpf([-allowance, allowance]))
        domain_lo, domain_hi = max(domain_lo, lo), min(domain_hi, hi)
        if suggest_split and hi - lo < best_width:
            contributions = [max(map(abs, _endpoints(term))) for term in terms]
            split_axis = int(np.argmax(contributions))
            best_width = hi - lo
    if suggest_split:
        return lower, (domain_lo, domain_hi), split_axis
    return lower, (domain_lo, domain_hi)
