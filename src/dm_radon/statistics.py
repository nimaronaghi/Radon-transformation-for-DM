"""How many recoil directions does it take to reject isotropy?

Implements the Monte Carlo likelihood-ratio test of Reynoso-Cordova, Bozorgnia
& Piro (2026): N directions are drawn from the signal sky distribution p over
equal-area cells, the alternative is the mixture (1 - mu) p_iso + mu p with
mu in [0, 1], and

    TS = 2 [max_mu log L(mu) - log L(0)],   Z = sqrt(median TS).

Here the maximization over mu is exact rather than on a grid. The required
number of events is the smallest N with Z >= the target significance.
The Asimov approximation replaces the median by the expectation for large N,
TS_A = 2 N KL(p || p_iso), so N_A = Z^2 / (2 KL).
"""

import numpy as np

from ._validation import finite_array, positive_integer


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
    """Asimov event count Z^2 / (2 KL(p || reference)); reference defaults to isotropy."""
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
        return np.sum(weights * excess / (1.0 + mu[:, None] * excess), axis=1)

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
                             max_batch_elements=4_000_000):
    """Test statistics TS for ``n_realizations`` pseudo-experiments of ``n_events``.

    Small samples are evaluated event by event; large ones through cell counts.
    Pseudo-experiments are processed in batches to bound memory.
    """
    p = _probabilities(probabilities)
    n_events = positive_integer(n_events, "n_events")
    n_realizations = positive_integer(n_realizations, "n_realizations")
    rng = np.random.default_rng() if rng is None else rng
    excess = p * p.size - 1.0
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
    """Expected significance Z = sqrt(median TS) for ``n_events`` signal events."""
    rng = np.random.default_rng([int(seed), int(n_events)])
    ts = isotropy_test_statistics(probabilities, n_events, n_realizations, rng)
    return float(np.sqrt(max(np.median(ts), 0.0)))


def events_to_reject_isotropy(probabilities, significance=3.0, n_realizations=2000,
                              seed=0, max_events=2_000_000):
    """Smallest N with median-significance Z >= ``significance`` (Monte Carlo).

    Pseudo-experiments for each N use a reproducible stream derived from
    ``seed`` and N. Returns ``numpy.inf`` if the threshold is not reached by
    ``max_events`` (for example, an isotropic map).
    """
    p = _probabilities(probabilities)
    guess = asimov_events(p, significance)
    if not np.isfinite(guess):
        return np.inf

    def reached(n):
        return median_significance(p, n, n_realizations, seed) >= significance

    high = max(1, int(np.ceil(guess)))
    while not reached(high):
        high *= 2
        if high > max_events:
            return np.inf
    # Walk down by halving until an N fails; N = 0 never reaches any significance.
    low = high // 2
    while low >= 1 and reached(low):
        high, low = low, low // 2
    while high - low > 1:
        middle = (low + high) // 2
        if reached(middle):
            high = middle
        else:
            low = middle
    return high


def significance_curve(probabilities, event_counts, n_realizations=2000, seed=0):
    """Median significance Z(N) for each N in ``event_counts``."""
    return np.array([median_significance(probabilities, int(n), n_realizations, seed)
                     for n in event_counts])
