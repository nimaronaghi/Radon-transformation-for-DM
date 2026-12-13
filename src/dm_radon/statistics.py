"""How many recoil directions does it take to reject isotropy?

Implements the Monte Carlo likelihood-ratio test of Reynoso-Cordova, Bozorgnia
& Piro (2026): N directions are drawn from the signal sky distribution p over
equal-area cells, the alternative is the mixture (1 - mu) p_iso + mu p with
mu in [0, 1], and

    TS = 2 [max_mu log L(mu) - log L(0)],   Z = sqrt(median TS).

Here the maximization over mu is exact rather than on a grid. Z is the
nominal (asymptotic) significance used by the paper; ``calibrated_significance``
checks it against simulated isotropic experiments. The median of a discrete
statistic is not monotonic in N, so the required number of events is taken
from a smooth fit Z(N) = a sqrt(N) + b to the Monte Carlo medians around the
crossing. The Asimov approximation replaces the median by the expectation for
large N, TS_A = 2 N KL(p || p_iso), so N_A = Z^2 / (2 KL).
"""

from math import ceil
from statistics import NormalDist

import numpy as np

from ._validation import finite_array, positive_integer, positive_scalar


def _probabilities(probabilities):
    p = finite_array(probabilities, "probabilities").reshape(-1)
    if p.size < 2 or np.any(p < 0) or not np.isclose(p.sum(), 1.0, rtol=1e-9, atol=1e-12):
        raise ValueError("probabilities must be nonnegative over >= 2 cells and sum to one")
    return p / p.sum()


def kl_divergence(p, q):
    """Kullback--Leibler divergence KL(p || q) in nats (q > 0 wherever p > 0)."""
    p, q = _probabilities(p), _probabilities(q)
    if p.shape != q.shape:
        raise ValueError("p and q must have the same number of cells")
    support = p > 0
    if np.any(q[support] <= 0):
        return np.inf
    return float(np.sum(p[support] * np.log(p[support] / q[support])))


def kl_from_isotropy(probabilities):
    p = _probabilities(probabilities)
    return kl_divergence(p, np.full_like(p, 1.0 / p.size))


def asimov_events(probabilities, significance=3.0, reference=None):
    """Asimov event count Z^2 / (2 KL(p || reference)); reference defaults to isotropy.

    Returns infinity for identical distributions and zero when ``p`` puts
    probability where ``reference`` has none (one such event is decisive).
    """
    significance = positive_scalar(significance, "significance")
    p = _probabilities(probabilities)
    q = np.full_like(p, 1.0 / p.size) if reference is None else _probabilities(reference)
    divergence = kl_divergence(p, q)
    return np.inf if divergence <= 1e-14 else significance**2 / (2.0 * divergence)


def _maximize_mixture(excess, counts=None, iterations=60):
    """Exact max over mu in [0,1] of sum log(1 + mu * excess), excess = r - 1 >= -1.

    ``excess`` is (n_realizations, n_terms); ``counts`` (same shape) weights the
    terms when cells rather than individual events are used. The objective is
    concave in mu, so the maximizer follows from bisection on its derivative.
    """
    weights = np.ones_like(excess) if counts is None else counts

    def slope(mu):
        # Empty cells contribute nothing, even where 1 + mu * excess rounds to zero.
        with np.errstate(divide="ignore", invalid="ignore"):
            terms = weights * excess / (1.0 + mu[:, None] * excess)
        return np.sum(np.where(weights > 0, terms, 0.0), axis=1)

    n = excess.shape[0]
    at_zero = slope(np.zeros(n))
    with np.errstate(divide="ignore", invalid="ignore"):
        at_one = np.sum(np.where(weights > 0, weights * excess / (1.0 + excess), 0.0), axis=1)
    low, high = np.zeros(n), np.ones(n)
    for _ in range(iterations):
        middle = 0.5 * (low + high)
        rising = slope(middle) > 0
        low = np.where(rising, middle, low)
        high = np.where(rising, high, middle)
    mu = np.where(at_zero <= 0, 0.0, np.where(at_one >= 0, 1.0, 0.5 * (low + high)))
    with np.errstate(divide="ignore", invalid="ignore"):
        terms = np.where(weights > 0, weights * np.log1p(mu[:, None] * excess), 0.0)
    return 2.0 * np.sum(terms, axis=1), mu


def isotropy_test_statistics(probabilities, n_events, n_realizations=2000, rng=None,
                             max_batch_elements=4_000_000, template=None):
    """Test statistics TS for ``n_realizations`` pseudo-experiments of ``n_events``.

    Events are drawn from ``probabilities`` and analysed with the signal
    ``template`` (by default the same map); drawing isotropic events against a
    signal template samples the null distribution. Small samples are evaluated
    event by event, large ones through cell counts, in memory-bounded batches.
    """
    p = _probabilities(probabilities)
    t = p if template is None else _probabilities(template)
    if t.shape != p.shape:
        raise ValueError("template and probabilities must have the same number of cells")
    n_events = positive_integer(n_events, "n_events")
    n_realizations = positive_integer(n_realizations, "n_realizations")
    rng = np.random.default_rng() if rng is None else rng
    excess = t * t.size - 1.0
    by_event = n_events <= p.size // 4
    width = n_events if by_event else p.size
    batch = max(1, min(n_realizations, max_batch_elements // width))
    results = []
    for start in range(0, n_realizations, batch):
        size = min(batch, n_realizations - start)
        if by_event:
            cells = rng.choice(p.size, size=(size, n_events), p=p)
            ts, _ = _maximize_mixture(excess[cells])
        else:
            counts = rng.multinomial(n_events, p, size=size).astype(float)
            ts, _ = _maximize_mixture(np.broadcast_to(excess, counts.shape), counts)
        results.append(ts)
    return np.concatenate(results)


def median_significance(probabilities, n_events, n_realizations=2000, seed=0):
    """Nominal significance Z = sqrt(median TS) for ``n_events`` signal events."""
    rng = np.random.default_rng([int(seed), int(n_events)])
    ts = isotropy_test_statistics(probabilities, n_events, n_realizations, rng)
    return float(np.sqrt(max(np.median(ts), 0.0)))


def significance_curve(probabilities, event_counts, n_realizations=2000, seed=0):
    """Median significance Z(N) for each N in ``event_counts``."""
    return np.array([median_significance(probabilities, int(n), n_realizations, seed)
                     for n in event_counts])


def _fit_crossing(event_counts, z, significance):
    """Least-squares fit Z = a sqrt(N) + b; returns (crossing, uncertainty) or None."""
    x = np.sqrt(np.asarray(event_counts, dtype=float))
    design = np.column_stack([x, np.ones_like(x)])
    (a, b), *_ = np.linalg.lstsq(design, z, rcond=None)
    if not a > 0:
        return None
    root = (significance - b) / a
    if root <= 0:
        return 0.0, 0.0
    dof = x.size - 2
    residual = z - design @ (a, b)
    variance = float(residual @ residual) / dof if dof > 0 else 0.0
    cov = variance * np.linalg.inv(design.T @ design)
    var_root = (cov[1, 1] + root**2 * cov[0, 0] + 2.0 * root * cov[0, 1]) / a**2
    return float(root**2), float(2.0 * root * np.sqrt(max(var_root, 0.0)))


def isotropy_threshold(probabilities, significance=3.0, n_realizations=2000, seed=0,
                       max_events=2_000_000, n_points=11, span=(0.75, 1.35)):
    """Events needed for a median (nominal) significance ``significance``.

    The median significance is evaluated by Monte Carlo on ``n_points``
    event counts spanning ``span`` times the expected crossing, the model
    Z(N) = a sqrt(N) + b is fitted and inverted, and the grid is re-centred
    until it brackets the crossing. Returns a dict with ``crossing`` (the
    fitted, continuous N), its ``uncertainty`` from the fit residuals,
    ``events`` = ceil(crossing) (at least 1; ``inf`` if beyond ``max_events``),
    and the evaluated ``event_counts`` and ``median_significance``.
    """
    p = _probabilities(probabilities)
    significance = positive_scalar(significance, "significance")
    max_events = positive_integer(max_events, "max_events")
    n_points = positive_integer(n_points, "n_points")
    if n_points < 3 or not 0 < span[0] < 1 < span[1]:
        raise ValueError("need n_points >= 3 and span = (low < 1 < high)")
    unreachable = {"events": np.inf, "crossing": np.inf, "uncertainty": np.nan,
                   "event_counts": [], "median_significance": []}
    center = asimov_events(p, significance)
    if not np.isfinite(center) or center * span[0] > max_events:
        return unreachable
    crossing, uncertainty = np.inf, np.nan
    for _ in range(8):
        low = max(1.0, span[0] * center)
        high = min(float(max_events), max(span[1] * center, low + 2.0))
        counts = np.unique(np.round(np.linspace(np.sqrt(low), np.sqrt(high), n_points) ** 2))
        if counts.size < 3:
            counts = np.arange(1, max(4, int(ceil(2 * center)) + 1))
        counts = counts[counts <= max_events].astype(int)
        z = significance_curve(p, counts, n_realizations, seed)
        fit = _fit_crossing(counts, z, significance)
        if fit is None:
            center *= 2.0
            if center * span[0] > max_events:
                return unreachable
            continue
        crossing, uncertainty = fit
        inside = counts[0] - 1 <= crossing <= counts[-1] + 1 or (counts[0] == 1 and crossing < 1)
        if inside or crossing > max_events:
            break
        center = float(np.clip(crossing, center / 4.0, center * 4.0))
    if crossing > max_events:
        return unreachable
    return {"events": max(1, int(ceil(crossing - 1e-9))), "crossing": crossing,
            "uncertainty": uncertainty, "event_counts": counts.tolist(),
            "median_significance": z.tolist()}


def events_to_reject_isotropy(probabilities, significance=3.0, n_realizations=2000,
                              seed=0, max_events=2_000_000):
    """Smallest N whose smoothed median significance reaches ``significance``.

    See ``isotropy_threshold``; pseudo-experiments for each N use a
    reproducible stream derived from ``seed`` and N. Returns ``numpy.inf`` if the
    threshold lies beyond ``max_events`` (for example, an isotropic map).
    """
    return isotropy_threshold(probabilities, significance, n_realizations, seed,
                              max_events)["events"]


def calibrated_significance(probabilities, n_events, n_realizations=2000, n_null=200_000,
                            seed=0):
    """Nominal and simulation-calibrated significance of the median signal TS.

    The nominal Z = sqrt(median TS) assumes the asymptotic null distribution of
    a likelihood ratio whose parameter sits on a boundary. Here the null is
    simulated instead: isotropic events are analysed with the same template,
    the tail probability P(TS_null >= median TS) is measured and converted into
    a one-sided Gaussian significance. Returns (nominal Z, calibrated Z, p-value);
    a p-value of zero means the significance exceeds what ``n_null`` resolves.
    """
    p = _probabilities(probabilities)
    n_events = positive_integer(n_events, "n_events")
    n_null = positive_integer(n_null, "n_null")
    rng = np.random.default_rng([int(seed), int(n_events), 1])
    median_ts = float(np.median(isotropy_test_statistics(p, n_events, n_realizations, rng)))
    isotropic = np.full_like(p, 1.0 / p.size)
    null = isotropy_test_statistics(isotropic, n_events, n_null, rng, template=p)
    p_value = float(np.mean(null >= median_ts * (1.0 - 1e-12)))
    calibrated = NormalDist().inv_cdf(1.0 - p_value) if p_value > 0 else np.inf
    return float(np.sqrt(max(median_ts, 0.0))), float(calibrated), p_value
