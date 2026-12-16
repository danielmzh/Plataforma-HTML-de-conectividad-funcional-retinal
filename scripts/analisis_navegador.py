"""Empaqueta sólo la información procesada necesaria para recalcular en el HTML."""
import base64
import gzip
import hashlib
import json
from almacenamiento import sha256


def preparar(root, data, source):
    expected = ('analisis_grupos.py', 'metricas_procesadas.py', 'set2_metricas.py')
    codes = {name: sha256(root/'scripts'/name) for name in expected}
    sources = dict(base=sha256(source) if source is not None else 'vacio', codigo=codes)
    cache = root/'datos/analisis/metricas.json.gz'
    cached = None
    if cache.exists():
        with gzip.open(cache, 'rt', encoding='utf-8') as stream:
            candidate = json.load(stream)
        if candidate.get('fuentes') == sources:
            cached = candidate
    if cached is not None:
        request = dict(tipo='metricas', muestras=data['samples'], contextos=cached['contextos'], metricas=cached['metricas'])
    else:
        fields = ('PI', 'TI_ON', 'TI_OFF', 'chirp_available')
        nodes = {reg: {protocol: [{key: node.get(key) for key in fields} for node in items]
            for protocol, items in protocols.items()} for reg, protocols in data['nodes'].items()}
        graphs = [{key: graph[key] for key in ('reg', 'protocol', 'condition', 'static')}
            | dict(chirp_conditions={phase: dict(static=condition['static'])
                for phase, condition in graph.get('chirp_conditions', {}).items()}) for graph in data['graphs']]
        request = dict(tipo='redes', base=dict(samples=data['samples'], nodes=nodes, graphs=graphs))
    modules = {name: (root/'scripts'/name).read_text() for name in (*expected, 'almacenamiento.py', 'analisis_web.py')}
    raw = json.dumps(request, ensure_ascii=False, allow_nan=False, separators=(',', ':')).encode('utf-8')
    bundle = dict(entrada=base64.b64encode(gzip.compress(raw, mtime=0)).decode('ascii'), modulos=modules, fuentes=sources,
                  motor='https://cdn.jsdelivr.net/pyodide/v0.27.7/full/')
    bundle['firma'] = hashlib.sha256(json.dumps(bundle, sort_keys=True).encode('utf-8')).hexdigest()
    return json.dumps(bundle, ensure_ascii=False, allow_nan=False, separators=(',', ':')).replace('<', '\\u003c')
