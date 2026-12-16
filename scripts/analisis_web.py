"""Entrada del navegador: mismo motor estadístico, sobre métricas o redes procesadas."""
from collections import Counter
from datetime import datetime, timezone
import json
import platform

import numpy as np
import scipy

from analisis_grupos import analizar, extraer, LABELS, POPULATIONS, SEED, RESAMPLES, BOOTSTRAPS, CEILING


def ejecutar(input_json, sources_json):
    request = json.loads(input_json)
    sources = json.loads(sources_json)
    if request['tipo'] == 'metricas':
        samples = request['muestras']
        contexts, metrics = request['contextos'], request['metricas']
    else:
        samples = request['base']['samples']
        contexts, metrics = extraer(request['base'])
    individuals = [str(s.get('individuo', reg)).strip().casefold() for reg, s in samples.items()]
    if len(set(individuals)) != len(individuals):
        raise ValueError('Hay registros duplicados del mismo individuo en la base procesada.')
    print('Calculando todos los contrastes e intervalos de confianza…', flush=True)
    designs, results = analizar(samples, contexts, metrics)
    summary = dict(planificados=len(results), estimables=sum(r['p'] is not None for r in results),
        relevantes_005=sum(r['p'] is not None and r['p']<.05 for r in results),
        ajustados_005=sum(r['p'] is not None and r['q_BH']<.05 for r in results))
    sources.update(semilla=SEED, permutaciones=RESAMPLES, bootstrap=BOOTSTRAPS, techo=CEILING)
    output = dict(version=1, estado='vigente', fuentes=sources,
        fecha_utc=datetime.now(timezone.utc).isoformat(), muestras=samples,
        grupos=dict(Counter(s['genotipo']+' · '+s['sexo'] for s in samples.values())),
        contextos=contexts, poblaciones=POPULATIONS, metricas=LABELS, contrastes=designs, resumen=summary,
        entorno=dict(motor='Python en navegador', python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__),
        resultados=[r for r in results if r['p'] is not None and r['p']<CEILING])
    return json.dumps(output, ensure_ascii=False, allow_nan=False, separators=(',', ':'))
