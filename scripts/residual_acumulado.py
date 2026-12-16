"""Pearson residual acumulado, con media por fase/bin del prefijo actual.

La residualización R resta la media entre las repeticiones disponibles de
cada fase y bin relativo. Es una proyección simétrica idempotente y R1=0.
Por ello la covarianza residual (R xi)'(R xj) = (R xi)' xj: se puede probar
condicionalmente con los coeficientes R xi fijos. No se congela una media
de j que debiera cambiar bajo la aleatorización.
"""
import numpy as np

CONTRACT = 'prefix_phase_projection_conditional_residual_v1'
METHOD = 'residual_acumulado_BY'


def calcular_prefijo(segments, pieces, index):
    selected = pieces[:index+1]
    phases = [s['phase'] for s in segments[:index+1]]
    n = selected[0].shape[1]
    i, j = np.triu_indices(n, 1)
    groups = {phase: [k for k, p in enumerate(phases) if p == phase] for phase in dict.fromkeys(phases)}
    reference = dict(type='prefix_phase_trial_mean', offline=False, trials=index+1,
        analysis_intervals=[[s['analysis_start'], s['analysis_end']] for s in segments[:index+1]],
        phase_trials={phase: len(ids) for phase, ids in groups.items()},
        mean_scope='current_prefix_only', projection='symmetric_idempotent_phase_bin_centering')
    if all(len(ids) < 2 for ids in groups.values()):
        return dict(p=np.ones(len(i)), r=np.zeros(len(i)), exact=np.zeros(len(i), bool)), reference, \
            'El prefijo necesita al menos dos repeticiones de una misma fase para estimar fluctuaciones residuales.'
    residuals = [None]*len(selected)
    for ids in groups.values():
        length = max(len(selected[k]) for k in ids)
        total, count = np.zeros((length, n), float), np.zeros(length, int)
        for k in ids:
            X = selected[k]
            total[:len(X)] += X
            count[:len(X)] += 1
        mean = total/count[:, None]
        for k in ids:
            residuals[k] = selected[k].astype(float)-mean[:len(selected[k])]
    D = np.concatenate([Y[::2]-Y[1::2] for Y in residuals])
    Z = np.concatenate([X[::2].astype(float)-X[1::2] for X in selected])
    dot = (D.T@Z)[i, j]
    variance4 = ((D*D).T@np.abs(Z))[i, j]
    exponent = np.divide(-.5*dot*dot, variance4, out=np.zeros_like(dot), where=variance4 > 1e-24)
    p = np.clip(2*np.exp(exponent)*(1+1e-10), np.nextafter(0., 1.), 1.)
    p[variance4 <= 1e-24] = 1.
    Y = np.concatenate(residuals)
    Y -= Y.mean(0)
    C = Y.T@Y
    norm = np.sqrt(np.maximum(np.diag(C), 0.))
    denominator = norm[i]*norm[j]
    r = np.divide(C[i, j], denominator, out=np.zeros_like(denominator), where=denominator > 1e-12)
    p[denominator <= 1e-12] = 1.
    return dict(p=p, r=np.clip(r, -1., 1.), exact=np.zeros(len(i), bool)), reference, None
