"""Ubicaciones compartidas por generación, ensamblado y verificaciones."""
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[1]
RESULTS = PROJECT/'datos/resultados'
TABLES = PROJECT/'datos/tablas'
MANIFESTS = PROJECT/'datos/manifiestos'
CACHE = PROJECT/'datos/cache/temporal_eventos'
PAYLOAD = RESULTS/'datos_explorador.json'
SOURCES = MANIFESTS/'fuentes.json'
HERE = PROJECT/'src'
DEST = PROJECT/'index.html'
