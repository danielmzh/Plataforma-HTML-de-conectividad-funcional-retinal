"""Residual local por aparición, con referencia vecina ajena al soporte.

El efecto es Pearson residual a retardo cero. El contraste usa el numerador
de su covarianza, condicionado a las referencias y a la primera neurona.
Bajo el nulo, los dos bins de j en cada ventana de 40 ms se intercambian
independientemente con probabilidad 1/2. Sus contribuciones son monedas con
pesos racionales fijados por i y su referencia. No se supone que los bins
sean observaciones independientes para una prueba t de Pearson.

Se calcula una cota bilateral válida de Hoeffding para todos los pares.
Cuando la cota permite una selección BY, se refina la cola con aritmética
entera exacta. Los p sin refinar siguen siendo cotas superiores válidas;
la decisión de refinar no puede hacerlos menores que el p exacto.
"""
import math
import numpy as np
from scipy.special import digamma

MIN_EXPOSURE_S = 6.
NEIGHBORS = 2
METHOD = 'residual_local_BY'
CONTRACT = 'neighbor_reference_conditional_covariance_v1'


def plan_local(segments, pieces, index, min_exposure=MIN_EXPOSURE_S):
    """Ventana cronológica simétrica, elegida sólo por duración y anotaciones."""
    support = {index}
    radius = 0
    while sum(len(pieces[k]) for k in support)*.02 < min_exposure and len(support) < len(pieces):
        radius += 1
        support.update(k for k in (index-radius, index+radius) if 0 <= k < len(pieces))
    support = sorted(support)
    references = {}
    for k in support:
        candidates = [j for j, s in enumerate(segments)
                      if j not in support and s['phase'] == segments[k]['phase']]
        before = [j for j in candidates if j < k][-NEIGHBORS:]
        after = [j for j in candidates if j > k][:NEIGHBORS]
        references[k] = before+after
    return support, references


def cola_exacta(weights, observed):
    """P bilateral de suma w*Bernoulli(1/2); coeficientes enteros sin FFT.

    Evaluar el polinomio en base 2**(K+1) almacena cada coeficiente en un
    dígito sin acarreo: ningún coeficiente supera 2**K. El módulo base-1
    suma exactamente los dígitos de la cola, también incluyendo empates.
    """
    weights = np.asarray(weights, dtype=np.int64)
    weights = weights[weights > 0]
    if not len(weights):
        return 1.
    divisor = int(np.gcd.reduce(weights))
    if observed % divisor:
        raise ValueError('Score fuera de la retícula')
    weights = weights//divisor
    observed = int(observed)//divisor
    support = int(weights.sum())
    if not 0 <= observed <= support:
        raise ValueError('Score fuera del soporte')
    observed = min(observed, support-observed)
    bits = len(weights)+1
    polynomial = 1
    unique, counts = np.unique(weights, return_counts=True)
    for weight, count in zip(unique, counts):
        polynomial *= pow(1+(1 << (bits*int(weight))), int(count))
    lower_digits = polynomial & ((1 << (bits*(observed+1)))-1)
    favorable = lower_digits % ((1 << bits)-1)
    return max(float(np.nextafter(0., 1.)), min(1., 2*favorable/(1 << len(weights))))


def calcular_local(segments, pieces, index, family_size):
    support, references = plan_local(segments, pieces, index)
    n = pieces[0].shape[1]
    i, j = np.triu_indices(n, 1)
    reference = dict(type='chronological_local_residual', phase=segments[index]['phase'],
        trials=len(support), offline=True, target_index=index, support_indices=support,
        minimum_exposure_s=MIN_EXPOSURE_S, neighbors_each_side=NEIGHBORS,
        analysis_intervals=[[segments[k]['analysis_start'], segments[k]['analysis_end']] for k in support],
        mean_references=[dict(event=k, phase=segments[k]['phase'], events=references[k],
            intervals=[[segments[t]['analysis_start'], segments[t]['analysis_end']] for t in references[k]])
            for k in support])
    empty = dict(p=np.ones(len(i)), r=np.zeros(len(i)), exact=np.zeros(len(i), bool))
    if any(not references[k] for k in support):
        return empty, reference, 'Faltan repeticiones vecinas de la misma fase fuera de la ventana analizada para estimar su media.'
    residuals, sums, counts = [], [], []
    for k in support:
        length = len(pieces[k])
        total = np.zeros((length, n), np.int64)
        count = np.zeros(length, np.int64)
        for t in references[k]:
            size = min(length, len(pieces[t]))
            total[:size] += pieces[t][:size]
            count[:size] += 1
        if np.any(count == 0) or np.any(count[::2] != count[1::2]):
            return empty, reference, 'Las repeticiones vecinas no cubren todos los bins de esta fase.'
        sums.append(total); counts.append(count)
        residuals.append(pieces[k].astype(float)-total/count[:, None])
    scale = math.lcm(*[int(c) for count in counts for c in np.unique(count)])
    differences, signs = [], []
    for k, total, count in zip(support, sums, counts):
        X = pieces[k].astype(np.int64)
        differences.append(scale*(X[::2]-X[1::2])-(total[::2]-total[1::2])*(scale//count[::2, None]))
        signs.append(X[::2]-X[1::2])
    D, Z = np.concatenate(differences), np.concatenate(signs)
    # Enteros pequeños en float64: estos productos siguen siendo exactos.
    Df, Zf = D.astype(float), Z.astype(float)
    dot = (Df.T@Zf)[i, j]
    variance4 = ((Df*Df).T@np.abs(Zf))[i, j]
    exponent = np.divide(-.5*dot*dot, variance4, out=np.zeros_like(dot), where=variance4 > 0)
    upper = np.clip(2*np.exp(exponent)*(1+1e-12), np.nextafter(0., 1.), 1.)
    upper[variance4 == 0] = 1.
    p, exact = upper.copy(), np.zeros(len(i), bool)
    # Máximo umbral posible de BY, fijado antes de consultar los resultados.
    bound = .05/(digamma(family_size+1)+np.euler_gamma)
    for pair in np.flatnonzero(upper <= bound):
        a, b = i[pair], j[pair]
        active = (D[:, a] != 0) & (Z[:, b] != 0)
        weights = np.abs(D[active, a])
        observed = int(weights[((D[active, a] > 0) == (Z[active, b] > 0))].sum())
        p[pair] = cola_exacta(weights, observed)
        if p[pair] > upper[pair]+1e-12:
            raise AssertionError('El p exacto excede su cota de Hoeffding')
        exact[pair] = True
    Y = np.concatenate(residuals)
    Y -= Y.mean(0)
    C = Y.T@Y
    norm = np.sqrt(np.maximum(np.diag(C), 0.))
    den = norm[i]*norm[j]
    r = np.divide(C[i, j], den, out=np.zeros_like(den), where=den > 1e-12)
    p[den <= 1e-12] = 1.
    return dict(p=p, r=np.clip(r, -1., 1.), exact=exact), reference, None
