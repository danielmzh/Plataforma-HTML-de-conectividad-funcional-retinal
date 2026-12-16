"""Contrastes automáticos de la base procesada; cada observación es un individuo."""
from collections import Counter, defaultdict
from datetime import datetime, timezone
from functools import lru_cache
import csv
import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path

import numpy as np
from scipy import stats

from almacenamiento import sha256
from metricas_procesadas import LABELS, POPULATIONS, poblaciones

ROOT = Path(__file__).resolve().parents[1]
SEED = 20261214
RESAMPLES = 9999
BOOTSTRAPS = 10000
EXACT_LIMIT = 20000
CEILING = .1
PROTOCOLS = dict(chirp='Chirp completo', barras='Barras · media de 8 direcciones',
                 imagenes='Imágenes naturales', tablero='Tablero')
METHODS = dict(residual_BY='Pearson residual · BY', correlacion_cruzada='Correlación cruzada',
               residual_BH='Pearson residual · BH (sensibilidad)')


def guardar_gz(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(path.suffix+'.tmp')
    with gzip.open(temp, 'wt', encoding='utf-8') as stream:
        json.dump(value, stream, ensure_ascii=False, allow_nan=False, separators=(',', ':'))
    temp.replace(path)


def leer(path):
    with gzip.open(path, 'rt', encoding='utf-8') as stream:
        return json.load(stream)


def firma(root):
    return dict(base=sha256(root/'datos/set2/explorador.json.gz'),
                codigo={name: sha256(root/'scripts'/name) for name in
                        ('analisis_grupos.py', 'metricas_procesadas.py', 'set2_metricas.py')},
                semilla=SEED, permutaciones=RESAMPLES, bootstrap=BOOTSTRAPS, techo=CEILING)


def media(values):
    return float(np.mean(values)) if values and all(v is not None for v in values) else None


def extraer(data):
    """Producto de métodos × estímulos/condiciones × diez poblaciones × métricas."""
    raw = defaultdict(dict)
    contexts = {}
    sample_ids = list(data['samples'])
    expected = defaultdict(set)
    for graph in data['graphs']:
        expected[graph['protocol']].add(graph['condition'])

    def add(graph, method, condition, edges, label):
        code = method+'/'+graph['protocol']+'/'+condition
        contexts[code] = dict(nombre=label, metodo=method, estimulo=graph['protocol'],
                              condicion=condition, agregado=False, sensibilidad=method=='residual_BH')
        raw[code][graph['reg']] = poblaciones(data['nodes'][graph['reg']][graph['protocol']], edges)

    for reg in sample_ids:
        for graph in (g for g in data['graphs'] if g['reg'] == reg):
            for method in ('residual_BY', 'correlacion_cruzada'):
                if method == 'residual_BY' and graph['protocol'] == 'tablero':
                    continue
                label = PROTOCOLS[graph['protocol']] if graph['protocol'] != 'barras' else 'Barras · '+graph['condition']
                add(graph, method, graph['condition'], graph['static'].get(method), label)
            if graph['protocol'] == 'chirp':
                for phase, condition in graph.get('chirp_conditions', {}).items():
                    for method in ('residual_BY', 'residual_BH'):
                        add(graph, method, phase, condition['static'].get(method), 'Chirp · '+phase)
        print('Topología y subredes:', reg, flush=True)

    def aggregate(code, sources, metadata):
        contexts[code] = metadata
        for reg in sample_ids:
            raw[code][reg] = {population: {metric: media([
                raw[source].get(reg, {}).get(population, {}).get(metric) for source in sources])
                for metric in LABELS} for population in POPULATIONS}

    for method in ('residual_BY', 'correlacion_cruzada'):
        sources = [method+'/barras/'+condition for condition in sorted(expected.get('barras', []))]
        bars = method+'/barras/promedio'
        aggregate(bars, sources, dict(nombre=PROTOCOLS['barras'], metodo=method, estimulo='barras',
                                     condicion='promedio', agregado=True, sensibilidad=False))
        protocols = ['chirp', 'barras', 'imagenes'] + (['tablero'] if method=='correlacion_cruzada' else [])
        sources = [bars if protocol=='barras' else method+'/'+protocol+'/completo' for protocol in protocols]
        aggregate(method+'/promedio/global', sources, dict(nombre='Promedio global de estímulos', metodo=method,
            estimulo='promedio', condicion='global', agregado=True, sensibilidad=False, protocolos=protocols))
    rows = []
    for code in contexts:
        for population in POPULATIONS:
            for metric in LABELS:
                rows.append(dict(contexto=code, poblacion=population, metrica=metric,
                    valores={reg: raw[code].get(reg, {}).get(population, {}).get(metric) for reg in sample_ids}))
    return contexts, rows


def disenos(samples):
    genotypes = sorted({s['genotipo'] for s in samples.values()}, key=lambda g: (g!='WT', g.casefold()))
    designs = []

    def add(role, label, groups, coefficients=None, strata=None):
        designs.append(dict(rol=role, nombre=label, grupos=groups, coeficientes=coefficients, estratos=strata))

    if genotypes:
        groups = [(g, s) for g in genotypes for s in ('hembra', 'macho')]
        add('S', 'S · macho − hembra, promedio entre genotipos', groups,
            [-1/len(genotypes), 1/len(genotypes)]*len(genotypes), list(range(len(genotypes))))
    for genotype in genotypes:
        add('S-g', 'Sexo en '+genotype+' · macho − hembra', [(genotype, 'hembra'), (genotype, 'macho')], [-1, 1], [0])
    for a, b in itertools.combinations(genotypes, 2):
        groups = [(a, 'hembra'), (a, 'macho'), (b, 'hembra'), (b, 'macho')]
        add('G', f'G · {b} − {a}, promedio entre sexos', groups, [-.5, -.5, .5, .5], [0, 1])
        add('G-H', f'G-H · {b} − {a} en hembras', [groups[0], groups[2]], [-1, 1], [0])
        add('G-M', f'G-M · {b} − {a} en machos', [groups[1], groups[3]], [-1, 1], [0])
        add('I', f'I · (macho − hembra) {b} − (macho − hembra) {a}', groups, [1, -1, -1, 1])
        if len(genotypes)>2:
            add('O', f'O · cuatro grupos: {a} y {b} × sexo', groups)
    if len(genotypes)>1:
        add('O', 'O · todos los grupos genotipo × sexo', [(g, s) for g in genotypes for s in ('hembra', 'macho')])
    return designs


@lru_cache(maxsize=32)
def pesos(counts, pairs):
    """Permuta etiquetas dentro de estratos; enumeración exacta si es viable."""
    rng = np.random.default_rng(SEED)
    offsets = np.cumsum((0,)+counts)
    total = math.prod(math.comb(counts[a]+counts[b], counts[b]) for a, b in pairs)
    exact = total <= EXACT_LIMIT
    matrix = np.zeros((total if exact else RESAMPLES, sum(counts)))
    options = []
    for a, b in pairs:
        ids = np.r_[np.arange(offsets[a], offsets[a+1]), np.arange(offsets[b], offsets[b+1])]
        if exact:
            options.append(list(itertools.combinations(ids, counts[b])))
        else:
            chosen = np.argsort(rng.random((RESAMPLES, len(ids))), axis=1)[:, :counts[b]]
            matrix[:, ids] -= 1/counts[a]/len(pairs)
            matrix[np.arange(RESAMPLES)[:, None], ids[chosen]] += (1/counts[a]+1/counts[b])/len(pairs)
    if exact:
        for i, selections in enumerate(itertools.product(*options)):
            for (a, b), chosen in zip(pairs, selections):
                matrix[i, offsets[a]:offsets[a+1]] = -1/counts[a]/len(pairs)
                matrix[i, offsets[b]:offsets[b+1]] = -1/counts[a]/len(pairs)
                matrix[i, list(chosen)] = 1/counts[b]/len(pairs)
    return matrix, exact


@lru_cache(maxsize=12)
def particiones(counts):
    # Matriz indicadora para ANOVA por permutación; mantiene los tamaños de celda.
    rng = np.random.default_rng(SEED)
    n = sum(counts)
    order = np.argsort(rng.random((RESAMPLES, n)), axis=1)
    output = np.zeros((RESAMPLES, len(counts), n))
    offset = 0
    for i, count in enumerate(counts):
        output[np.arange(RESAMPLES)[:, None], i, order[:, offset:offset+count]] = 1/np.sqrt(count)
        offset += count
    return output


def contraste(blocks, design):
    counts = tuple(map(len, blocks))
    if not counts or min(counts)<2:
        raise ValueError('Se requieren al menos dos individuos disponibles en cada celda del contraste.')
    means = np.array([v.mean() for v in blocks])
    coefficients = design['coeficientes']
    values = np.concatenate(blocks)
    if design['rol'] == 'O':
        center = values-values.mean()
        total = float(center@center)
        observed = float(sum(len(v)*(v.mean()-values.mean())**2 for v in blocks))
        if total < 1e-24:
            return 1., 0., 'ANOVA por permutación', 1/(RESAMPLES+1)
        null = np.sum((particiones(counts)@center)**2, axis=1)
        p = float((1+np.count_nonzero(null>=observed-max(1e-14, abs(observed)*1e-12)))/(RESAMPLES+1))
        return p, min(1., observed/total), 'ANOVA por permutación · Monte Carlo', 1/(RESAMPLES+1)
    effect = float(np.dot(coefficients, means))
    if design['rol'] == 'I':
        c = np.array(coefficients)
        terms = np.array([v.var(ddof=1)/len(v) for v in blocks])*c*c
        variance = float(terms.sum())
        if variance < 1e-28:
            if abs(effect)<1e-14:
                return 1., effect, 'Contraste Welch–Satterthwaite', None
            raise ValueError('Sin varianza residual para estimar el error de la interacción.')
        df = variance**2/sum(t*t/(n-1) for t, n in zip(terms, counts))
        return float(2*stats.t.sf(abs(effect)/np.sqrt(variance), df)), effect, 'Contraste Welch–Satterthwaite', None
    if design['rol'] == 'S':
        pairs = tuple((i, i+1) for i in range(0, len(blocks), 2))
    elif design['rol'] == 'G':
        pairs = ((0, 2), (1, 3))
    else:
        pairs = ((0, 1),)
    matrix, exact = pesos(counts, pairs)
    null = matrix@values
    tol = max(1e-14, abs(effect)*1e-12)
    hits = int(np.count_nonzero(abs(null)>=abs(effect)-tol))
    p = hits/len(null) if exact else (1+hits)/(len(null)+1)
    return p, effect, 'Permutación bilateral '+('exacta' if exact else 'Monte Carlo'), (1/len(null) if exact else 1/(len(null)+1))


def intervalo(blocks, design, key):
    seed = int.from_bytes(hashlib.sha256((str(SEED)+key).encode()).digest()[:8], 'little')
    rng = np.random.default_rng(seed)
    means = np.array([v[rng.integers(len(v), size=(BOOTSTRAPS, len(v)))].mean(1) for v in blocks])
    if design['rol'] != 'O':
        values = np.array(design['coeficientes'])@means
    else:
        # Eta²: se necesitan también los segundos momentos de cada remuestreo.
        rng = np.random.default_rng(seed)
        sums, sums2 = [], []
        counts = np.array([len(v) for v in blocks])
        for v in blocks:
            bootstrap = v[rng.integers(len(v), size=(BOOTSTRAPS, len(v)))]
            sums.append(bootstrap.sum(1)); sums2.append((bootstrap**2).sum(1))
        sums = np.array(sums)
        grand = sums.sum(0)/counts.sum()
        between = np.sum(counts[:, None]*(sums/counts[:, None]-grand)**2, axis=0)
        total = np.sum(sums2, axis=0)-counts.sum()*grand**2
        values = np.clip(np.divide(between, total, out=np.zeros_like(total), where=total>1e-24), 0, 1)
    return np.quantile(values, [.025, .975]).tolist()


def analizar(samples, contexts, metrics):
    designs = disenos(samples)
    results = []
    for metric in metrics:
        values = metric['valores']
        for number, design in enumerate(designs):
            blocks = [np.array([values.get(reg) for reg, sample in samples.items()
                if (sample['genotipo'], sample['sexo']) == tuple(group) and values.get(reg) is not None], float)
                for group in design['grupos']]
            counts = {' · '.join(group): len(v) for group, v in zip(design['grupos'], blocks)}
            row = {k: metric[k] for k in ('contexto', 'poblacion', 'metrica')}
            row.update(contraste=number, rol=design['rol'], n=sum(counts.values()), n_grupos=counts,
                       p=None, efecto=None, ic95=None, prueba=None, resolucion_p=None)
            try:
                p, effect, method, resolution = contraste(blocks, design)
                row.update(p=p, efecto=effect, prueba=method, resolucion_p=resolution)
                if p < CEILING:
                    key = '|'.join(str(row[k]) for k in ('contexto', 'poblacion', 'metrica', 'contraste'))
                    row['ic95'] = intervalo(blocks, design, key)
            except ValueError as exc:
                row['no_estimable'] = str(exc)
            results.append(row)
    # La familia incluye TODOS los contrastes planificados; NE se conserva como p=1.
    ps = np.array([r['p'] if r['p'] is not None else 1. for r in results])
    order = np.argsort(ps)
    q = np.ones(len(ps))
    if len(ps):
        q[order] = np.minimum(1, np.minimum.accumulate((ps[order]*len(ps)/np.arange(1, len(ps)+1))[::-1])[::-1])
    for row, value in zip(results, q):
        row['q_BH'] = float(value)
    return designs, results


def ejecutar(root=ROOT, forzar=False):
    root = Path(root)
    source = root/'datos/set2/explorador.json.gz'
    if not source.exists():
        raise ValueError('No existe una base procesada. Importa una preparación primero.')
    fingerprint = firma(root)
    folder = root/'datos/analisis'
    path = folder/'resultados.json.gz'
    if not forzar and path.exists() and leer(path).get('fuentes') == fingerprint:
        print('Análisis vigente: se reutilizan los resultados guardados.', flush=True)
        return leer(path)
    data = leer(source)
    individuals = [str(s.get('individuo', reg)).strip().casefold() for reg, s in data['samples'].items()]
    if len(set(individuals)) != len(individuals):
        raise ValueError('La base contiene más de un registro del mismo individuo; resuelve la duplicación antes de contrastar.')
    metric_signature = {key: fingerprint[key] for key in ('base',)}
    metric_signature['codigo'] = fingerprint['codigo']
    cache = folder/'metricas.json.gz'
    if cache.exists() and (saved:=leer(cache)).get('fuentes') == metric_signature:
        contexts, metrics = saved['contextos'], saved['metricas']
    else:
        contexts, metrics = extraer(data)
        guardar_gz(cache, dict(fuentes=metric_signature, contextos=contexts, metricas=metrics))
    print('Calculando', len(metrics), 'combinaciones de red/estímulo/métrica.', flush=True)
    designs, results = analizar(data['samples'], contexts, metrics)
    summary = dict(planificados=len(results), estimables=sum(r['p'] is not None for r in results),
                   relevantes_005=sum(r['p'] is not None and r['p']<.05 for r in results),
                   ajustados_005=sum(r['p'] is not None and r['q_BH']<.05 for r in results))
    output = dict(version=1, fuentes=fingerprint, fecha_utc=datetime.now(timezone.utc).isoformat(),
        muestras=data['samples'], grupos=dict(Counter(s['genotipo']+' · '+s['sexo'] for s in data['samples'].values())),
        contextos=contexts, poblaciones=POPULATIONS, metricas=LABELS, contrastes=designs,
        resumen=summary, resultados=results)
    guardar_gz(path, output)
    print('Análisis terminado:', summary, flush=True)
    return output


if __name__ == '__main__':
    ejecutar()
