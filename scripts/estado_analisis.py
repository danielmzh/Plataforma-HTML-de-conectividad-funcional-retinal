"""Lectura del informe para HTML/API, sin cargar dependencias científicas."""
import gzip
import json
from almacenamiento import sha256


def publico(root):
    source = root/'datos/set2/explorador.json.gz'
    path = root/'datos/analisis/resultados.json.gz'
    if not source.exists():
        return dict(estado='sin_base', mensaje='Importa datos para crear la base procesada.')
    if not path.exists():
        return dict(estado='pendiente', mensaje='La base está disponible. Ejecuta el análisis de grupos.')
    with gzip.open(path, 'rt', encoding='utf-8') as stream:
        data = json.load(stream)
    expected = ('analisis_grupos.py', 'metricas_procesadas.py', 'set2_metricas.py')
    sources = data.get('fuentes', {})
    if sources.get('base') != sha256(source) or sources.get('codigo') != {
            name: sha256(root/'scripts'/name) for name in expected}:
        return dict(estado='pendiente', mensaje='La base o el método cambió. Actualiza el análisis para ver resultados vigentes.')
    data['resultados'] = [row for row in data['resultados'] if row['p'] is not None and row['p']<sources['techo']]
    return dict(data, estado='vigente')
