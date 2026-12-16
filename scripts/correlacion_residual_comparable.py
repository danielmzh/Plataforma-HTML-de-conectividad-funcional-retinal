"""Pearson residual + shuffle exacto por ensayos, compatible con trials desiguales.

La media se retira por fase/condición y tiempo relativo, usando todos los
ensayos que alcanzan cada bin. Las permutaciones se restringen a ensayos de
igual longitud y bloques cronológicos de hasta cinco. Así la máscara de datos,
las medias y el denominador de Pearson permanecen invariantes. El p exacto
contrasta coincidencias sin centrar, equivalentes al numerador residual.
"""
from itertools import permutations
from functools import lru_cache
import numpy as np


@lru_cache(None)
def permutaciones(m):
    return np.array(list(permutations(range(m))), dtype=int)


def covarianza_residual(strata):
    """Suma de productos residuales; medias independientes por fase/condición."""
    n = strata[0][0].shape[1]
    C = np.zeros((n, n), float)
    total = 0
    for trials in strata:
        lengths = [len(x) for x in trials]
        T = max(lengths)
        sums = np.zeros((T, n), float)
        counts = np.zeros(T, int)
        for X in trials:
            Y = X.astype(np.float32)
            C += (Y.T@Y).astype(float)
            sums[:len(X)] += X
            counts[:len(X)] += 1
            total += len(X)
        weighted_mean = sums/np.sqrt(counts[:, None])
        C -= weighted_mean.T@weighted_mean
    v = np.maximum(np.diag(C), 0.)
    den = np.sqrt(v[:, None]*v[None, :])
    r = np.divide(C, den, out=np.zeros_like(C), where=den > 1e-12)
    np.fill_diagonal(r, np.where(v > 1e-12, 1., 0.))
    return C/total, np.clip(r, -1, 1), v > 1e-12, total


def bloques(strata, size=5):
    for s, trials in enumerate(strata):
        # Se respeta el orden cronológico dentro de cada longitud disponible.
        for length in sorted({len(X) for X in trials}):
            indices = [i for i, X in enumerate(trials) if len(X) == length]
            for start in range(0, len(indices), size):
                ids = indices[start:start+size]
                yield s, ids, np.stack([trials[i] for i in ids])


def inferir(strata, realizaciones=0, seed=0):
    """p observado y p de 99 permutaciones, reutilizando la PMF exacta invariante.

    Bajo permutaciones independientes de filas/columnas dentro de un bloque,
    el conjunto de scores de todos los matchings no cambia. Se calcula esa
    distribución una sola vez por pareja y se evalúan los scores aleatorios.
    Esto es equivalente a repetir el shuffle exacto en cada realización.
    """
    if not strata or any(len(g) < 2 for g in strata):
        raise ValueError('La correlación residual necesita al menos dos ensayos por fase')
    n = strata[0][0].shape[1]
    if any(X.ndim != 2 or X.shape[1] != n or not np.isin(X, [0, 1]).all()
           for g in strata for X in g):
        raise ValueError('Actividad binaria con las mismas unidades requerida')
    i, j = np.triu_indices(n, 1)
    P = len(i)
    observed = np.zeros(P, np.int32)
    simulated = np.zeros((P, realizaciones), np.int32)
    block_scores = []
    rng = np.random.default_rng(seed)
    first = [[X.copy() for X in g] for g in strata] if realizaciones else None
    permutation_log = []
    for s, ids, X in bloques(strata):
        m, T, _ = X.shape
        z = X.transpose(2, 0, 1).reshape(n*m, T).astype(np.float32)
        gram = np.rint((z@z.T).reshape(n, m, n, m)[i, :, j, :]).astype(np.int32)
        observed += np.trace(gram, axis1=1, axis2=2)
        perms = permutaciones(m)
        dtype = np.int16 if m*T < 32767 else np.int32
        scores = np.empty((P, len(perms)), dtype=dtype)
        for k, perm in enumerate(perms):
            scores[:, k] = gram[:, np.arange(m), perm].sum(1)
        block_scores.append(scores)
        for b in range(realizaciones):
            permutation = np.argsort(rng.random((n, m)), axis=1)
            score = np.zeros(P, np.int32)
            for r in range(m):
                score += gram[np.arange(P), permutation[i, r], permutation[j, r]]
            simulated[:, b] += score
            if b == 0:
                for u in range(n):
                    for r, trial_id in enumerate(ids):
                        first[s][trial_id][:, u] = X[permutation[u, r], :, u]
                permutation_log.append(dict(estrato=s, ensayos=ids, permutacion=permutation))
    covariance, r, estimable, total = covarianza_residual(strata)
    p = np.ones(P, float)
    p_null = np.ones((P, realizaciones), float)
    estimable_pairs = estimable[i] & estimable[j]
    for k in np.flatnonzero(estimable_pairs):
        dist = np.ones(1)
        shift = 0
        for scores in block_scores:
            values = scores[k].astype(int)
            low = int(values.min())
            shift += low
            hist = np.bincount(values-low).astype(float)/len(values)
            dist = np.convolve(dist, hist)
        dist /= dist.sum()
        lower = np.cumsum(dist)
        upper = np.cumsum(dist[::-1])[::-1]
        idx = int(observed[k]-shift)
        if not 0 <= idx < len(dist):
            raise AssertionError('Score observado fuera del soporte')
        p[k] = min(1., 2*min(lower[idx], upper[idx]))
        if realizaciones:
            indices = simulated[k]-shift
            if np.any(indices < 0) or np.any(indices >= len(dist)):
                raise AssertionError('Score simulado fuera del soporte')
            p_null[k] = np.minimum(1., 2*np.minimum(lower[indices], upper[indices]))
    return dict(i=i, j=j, p=p, r=r, cov=covariance, estimable=estimable,
                p_nulos=p_null, primera_realizacion=first, permutaciones=permutation_log,
                exposicion_s=total*.02, bloques=len(block_scores),
                estratos=len(strata), ensayos=sum(len(g) for g in strata),
                longitudes=np.array([len(x) for g in strata for x in g]))
