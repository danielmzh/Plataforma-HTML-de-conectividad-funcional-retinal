"""Tres vistas: global y dos temporales de Pearson residual.

Cada corte local es una aparición cronológica. Su soporte se amplía sólo
por duración; las medias usan referencias vecinas de la misma fase fuera
del soporte. No se agrupan todas las repeticiones del registro.
"""
from pathlib import Path

import numpy as np
from scipy.stats import false_discovery_control

from rutas import CACHE
from cache_calculos import CacheCalculos, identity

CONTRACT = 'local_residual_BH_and_prefix_residual_BY_v3'
CROSS_CACHE_CONTRACT = 'phase_cross_exact_joint_BY_v1'
from residual_local import (calcular_local, METHOD as LOCAL_METHOD, CONTRACT as LOCAL_CONTRACT,
                            MIN_EXPOSURE_S, NEIGHBORS)
from residual_acumulado import calcular_prefijo, METHOD, CONTRACT as PREFIX_CONTRACT
PHASE_METHOD = 'residual_local_BH'
BIN_S = .02
ALPHA = .05


def seleccion(n, count, mode):
    local = mode == 'phase'
    correction = 'BH' if local else 'BY'
    return dict(type=correction, correction=correction, alpha=ALPHA,
                family='all_pairs_all_local_appearances' if local else 'all_pairs_all_prefixes',
                family_size=n*(n-1)//2*count, estimates=count,
                test='conditional_local_residual_covariance' if local else 'conditional_prefix_residual_covariance',
                contract=CONTRACT, bin_s=BIN_S, jitter_s=.04, lags_ms=[0],
                lag_correction='none', temporal_correction='joint_'+correction,
                p_computation='exact_integer_tail_or_conservative_Hoeffding_bound' if local else 'conservative_Hoeffding_bound',
                effect='local_residual_Pearson' if local else 'prefix_residual_Pearson',
                sensitivity_analysis=local, fdr_assumption='independence_or_PRDS_unverified' if local else 'arbitrary_dependence_with_valid_p',
                retrospective=True)


def inferir_series(segments, pieces, units, cache_root=CACHE, on_progress=None):
    if not segments or len(segments) != len(pieces):
        raise ValueError('Fases y actividad incompatibles')
    n = len(units)
    if any(X.ndim != 2 or X.shape[1] != n or len(X) < 2 or len(X) % 2 for X in pieces):
        raise ValueError('Cada fase necesita ventanas completas de dos bins y la misma población')
    i, j = np.triu_indices(n, 1)
    context = identity(CROSS_CACHE_CONTRACT, units, segments,
                       *[identity(X.shape, X.dtype.str, X.tobytes()) for X in pieces])
    cache = CacheCalculos(Path(cache_root)/'tareas', identity(PREFIX_CONTRACT, context))
    local_cache = CacheCalculos(Path(cache_root)/'tareas', identity(LOCAL_CONTRACT, context, MIN_EXPOSURE_S, NEIGHBORS))
    cumulative, cumulative_meta, local, local_meta = [], [], [], []
    for index in range(len(segments)):
        task = dict(event=index)
        result = cache.get_arrays('prefix_conditional_residual', task)
        meta = cache.get('prefix_conditional_residual', task)
        if result is None or meta is None:
            result, reference, reason = calcular_prefijo(segments, pieces, index)
            meta = dict(reference=reference, reason=reason)
            cache.put_arrays('prefix_conditional_residual', task, result)
            cache.put('prefix_conditional_residual', task, meta)
        cumulative.append(result); cumulative_meta.append(meta)
        task = dict(event=index)
        result = local_cache.get_arrays('local_residual', task)
        meta = local_cache.get('local_residual', task)
        if result is None or meta is None:
            result, reference, reason = calcular_local(segments, pieces, index, len(i)*len(segments))
            meta = dict(reference=reference, reason=reason)
            local_cache.put_arrays('local_residual', task, result)
            local_cache.put('local_residual', task, meta)
        local.append(result); local_meta.append(meta)
        if on_progress is not None:
            on_progress(index + 1, len(segments))

    def adjusted(stats, method='by'):
        ps = np.stack([r['p'] for r in stats])
        return false_discovery_control(ps, axis=None, method=method).reshape(ps.shape)

    local_q, local_by_q, cumulative_q = adjusted(local, 'bh'), adjusted(local), adjusted(cumulative)

    def edges(result, q):
        output = []
        for k in np.flatnonzero(q <= ALPHA):
            a, b = int(i[k]), int(j[k])
            lag = float(result['lags'][k]) if 'lags' in result else None
            if lag is not None and lag < 0:
                a, b = b, a
            output.append([a, b, round(float(result['r'][k]), 8), lag is not None and lag != 0,
                           abs(lag) if lag is not None else None, float(result['p'][k]), float(q[k]),
                           'exact_integer_tail' if result['exact'][k] else 'conservative_Hoeffding_bound'])
        return output

    phase_frames, cumulative_frames = [], []
    for index, segment in enumerate(segments):
        meta = local_meta[index]
        phase_frames.append(dict(start=segment['start'], end=segment['end'], segment=segment,
            mode='phase', estimate_id=f'local_phase_{index+1}',
            exposure=round(sum(len(pieces[k]) for k in meta['reference']['support_indices'])*BIN_S, 8),
            selection=seleccion(n, len(segments), 'phase'), reference=meta['reference'],
            by_reference_count=int(np.sum(local_by_q[index] <= ALPHA)),
            edges={} if meta['reason'] else {PHASE_METHOD: edges(local[index], local_q[index])},
            reasons={PHASE_METHOD: meta['reason']} if meta['reason'] else {}))
        meta = cumulative_meta[index]
        cumulative_frames.append(dict(start=segments[0]['start'], end=segment['end'], segment=segment,
            mode='cumulative', estimate_id=f'prefix_{index+1}',
            exposure=round(sum(len(X) for X in pieces[:index+1])*BIN_S, 8),
            selection=seleccion(n, len(segments), 'cumulative'), reference=meta['reference'],
            edges={} if meta['reason'] else {METHOD: edges(cumulative[index], cumulative_q[index])},
            reasons={METHOD: meta['reason']} if meta['reason'] else {}))
    return cumulative_frames, phase_frames
