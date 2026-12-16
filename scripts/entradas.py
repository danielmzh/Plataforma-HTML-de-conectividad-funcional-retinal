"""Contrato portable de entradas: rutas locales, archivos inmutables y SHA-256."""
import json
from pathlib import Path
import unicodedata

from almacenamiento import sha256

PROJECT = Path(__file__).resolve().parents[1]
MANIFEST = PROJECT / 'entradas.json'
PROTOCOLS = {'chirp': 6, 'barras': 8, 'tablero': 9, 'imagenes': 10}


def normalizar_genotipo(value, existentes=()):
    if not isinstance(value, str) or any(ord(c) < 32 or ord(c) == 127 for c in value):
        raise ValueError('El genotipo debe ser un nombre de texto sin caracteres de control.')
    name = ' '.join(unicodedata.normalize('NFC', value).split())
    if not name or len(name) > 80:
        raise ValueError('Escribe un genotipo de entre 1 y 80 caracteres.')
    for existing in existentes:
        if existing.casefold() == name.casefold():
            return existing
    return name


def ruta(relative):
    path = PROJECT / relative
    if Path(relative).is_absolute() or not path.resolve().is_relative_to(PROJECT.resolve()):
        raise ValueError(f'La entrada debe estar dentro del proyecto: {relative}')
    return path


def cargar(verificar=False):
    data = json.loads(MANIFEST.read_text(encoding='utf-8'))
    if data.get('version') != 1 or not data.get('muestras'):
        raise ValueError('entradas.json requiere version: 1 y muestras no vacías')
    individuals = set()
    for reg, sample in data['muestras'].items():
        if not reg or Path(reg).name != reg or reg in ('.', '..'):
            raise ValueError(f'ID inválido: {reg}')
        individual = sample['individuo']
        if not individual or individual in individuals:
            raise ValueError(f'Individuo duplicado o vacío: {individual}')
        individuals.add(individual)
        if sample['sexo'] not in ('hembra', 'macho'):
            raise ValueError(f'Sexo desconocido: {reg}')
        normalizar_genotipo(sample.get('genotipo'))
        if set(sample['protocolos']) != set(PROTOCOLS):
            raise ValueError(f'{reg}: se requieren los cuatro protocolos {list(PROTOCOLS)}')
        entries = [sample['coordenadas']]
        entries += [entry for p in sample['protocolos'].values() for entry in (p['spikes'], p['eventos'])]
        for entry in entries:
            path = ruta(entry['ruta'])
            if len(entry['sha256']) != 64:
                raise ValueError(f'Hash inválido: {path}')
            if verificar and (not path.is_file() or sha256(path) != entry['sha256']):
                raise ValueError(f'Falta o cambió una entrada: {path}')
    return data
