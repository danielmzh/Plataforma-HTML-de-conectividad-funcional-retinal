"""Exposición proporcional y discretización binaria en el reloj de adquisición."""
import numpy as np


def repartir(capacidades, total):
    """Mayores restos: prefijos proporcionales por evento; suma exacta, sin aleatoriedad."""
    cap = np.asarray(capacidades, dtype=np.int64)
    if np.any(cap < 1) or not 0 < total <= cap.sum():
        raise ValueError('Exposición incompatible con los eventos')
    ideal = total*cap/cap.sum()
    result = np.floor(ideal).astype(np.int64)
    order = np.argsort(-(ideal-result), kind='stable')
    result[order[:int(total-result.sum())]] += 1
    if np.any(result < 1) or np.any(result > cap) or result.sum() != total:
        raise ValueError('No se puede representar cada evento con esa exposición')
    return result


def actividad(rec, events, bin_s=.02, offset_bins=0):
    pieces = []
    fs = rec['fs']
    width = int(round(bin_s*fs))
    if not np.isclose(width/fs, bin_s) or offset_bins not in (0, 1):
        raise ValueError('Bin incompatible con la frecuencia o desplazamiento')
    for event in events:
        row = event['row']
        start = int(row['start_event'])+offset_bins*width
        bins = int(round(event['duracion_s']*fs/width))-2*offset_bins
        if bins % 2 or bins < 2: raise ValueError('Ventana incompleta')
        end = start+bins*width
        X = np.zeros((bins, len(rec['spikes'])), dtype=np.uint8)
        for u, ts in enumerate(rec['spikes'].values()):
            # Buscar en segundos antes de convertir: sólo materializar los spikes del evento.
            a, b = np.searchsorted(ts, [start/fs, end/fs], side='left')
            idx = (np.rint(ts[a:b]*fs).astype(np.int64)-start)//width
            X[np.unique(idx), u] = 1
        pieces.append(X.reshape(-1, 2, X.shape[1]))
    return np.concatenate(pieces, axis=0)
