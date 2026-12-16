"""Evita registrar dos veces una identidad o una adquisición HDF5 idéntica."""
import re
from entradas import PROTOCOLS


def individuo_predeterminado(reg):
    return re.split('-t', reg, maxsplit=1, flags=re.IGNORECASE)[0]


class EntradaDuplicada(ValueError):
    def __init__(self, coincidencias, protocolos=()):
        self.coincidencias = sorted(set(coincidencias))
        self.protocolos = sorted(set(protocolos))
        detail = ('Los registros de ' + ', '.join(self.protocolos) + ' ya existen' if self.protocolos
                  else 'La preparación o el individuo ya existe')
        super().__init__(detail + ' en ' + ', '.join(self.coincidencias) +
                         '. No se guardó otra copia. Puedes consultar la preparación existente o recalcular la base.')

    def respuesta(self):
        return dict(error=str(self), codigo='duplicado', coincidencias=self.coincidencias,
                    protocolos=self.protocolos)


def comprobar_duplicados(samples, reg, individual, huellas=None):
    """Los CSV y coordenadas compartidos son válidos; un mismo registro de spikes no."""
    normalize = lambda value: value.strip().casefold()
    identities = [name for name, sample in samples.items()
                  if normalize(name) == normalize(reg) or
                  normalize(sample['individuo']) == normalize(individual)]
    if identities:
        raise EntradaDuplicada(identities)
    if huellas is None:
        return
    allowed = {protocol + '.hdf5' for protocol in PROTOCOLS}
    if not isinstance(huellas, dict) or not set(huellas) <= allowed:
        raise ValueError('Huellas de archivos no válidas.')
    for digest in huellas.values():
        if not isinstance(digest, str) or len(digest) != 64 or any(c not in '0123456789abcdefABCDEF' for c in digest):
            raise ValueError('Se requiere una huella SHA-256 por archivo HDF5.')
    matches, protocols = [], []
    for protocol in PROTOCOLS:
        digest = huellas.get(protocol + '.hdf5')
        if not digest:
            continue
        found = [name for name, sample in samples.items()
                 if sample['protocolos'][protocol]['spikes']['sha256'].lower() == digest.lower()]
        if found:
            matches.extend(found)
            protocols.append(protocol)
    if matches:
        raise EntradaDuplicada(matches, protocols)
