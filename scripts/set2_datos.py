"""Carga validada y exposición común para las muestras de entradas.json."""
import csv
import io
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
from entradas import MANIFEST as META, cargar, ruta, PROTOCOLS
from actividad import repartir, actividad
from almacenamiento import sha256


def muestras():
    return {reg: {key: sample.get(key) for key in
        ('individuo', 'genotipo', 'sexo', 'edad_meses')} |
        dict(metadata_source=str(META.relative_to(ROOT)))
        for reg, sample in cargar()['muestras'].items()}


def archivo(reg, protocol):
    return ruta(cargar()['muestras'][reg]['protocolos'][protocol]['spikes']['ruta'])


def leer(reg, protocol):
    path = archivo(reg, protocol)
    with h5py.File(path) as f:
        attrs = {k: v.item() if isinstance(v, np.generic) else v for k,v in f.attrs.items()}
        fs = float(attrs['sampling_rate'])
        duration = (attrs['raw_end_sample']-attrs['raw_start_sample'])/fs
        expected = cargar()['muestras'][reg]['protocolos'][protocol]['raw_index']
        if not np.isfinite(fs) or fs <= 0 or duration <= 0 or attrs['raw_index'] != expected:
            raise ValueError(f'Reloj o adquisición incompatible: {path}')
        if len(f['spiketimes']) < 2:
            raise ValueError(f'Se requieren al menos dos unidades: {path}')
        if any(f['spiketimes'][u].dtype.kind not in 'iu' for u in f['spiketimes']):
            raise ValueError(f'Los spikes deben ser muestras enteras: {path}')
        spikes = {u: np.asarray(f['spiketimes'][u], np.int64)/fs
                  for u in sorted(f['spiketimes'], key=lambda u:int(u.split('_')[-1]))}
    if any(np.any(np.diff(x)<0) or np.any(x<0) or np.any(x>=duration) for x in spikes.values()):
        raise ValueError(f'Spikes fuera del reloj local: {path}')
    return dict(raw=attrs['raw_index'], registro=reg, path=path, attrs=attrs,
                fs=fs, duration=duration, spikes=spikes)


def eventos(rec, protocol):
    reg = rec['registro']
    path = ruta(cargar()['muestras'][reg]['protocolos'][protocol]['eventos']['ruta'])
    rows = list(csv.DictReader(io.StringIO(path.read_text(encoding='utf-8-sig'))))
    for r in rows:
        for key in ('start_event_sec','end_event_sec','event_duration_sec'):
            r[key] = float(r[key])
        r['n_frames'] = int(r['n_frames'])
        r['frame_errors'] = int(r.get('#repeated_frames') or 0)
        if not all(np.isfinite(r[k]) for k in ('start_event_sec','end_event_sec','event_duration_sec')):
            raise ValueError(f'Tiempos no finitos: {path}')
        if not np.isclose(r['end_event_sec']-r['start_event_sec'], r['event_duration_sec'], atol=1/rec['fs'], rtol=0):
            raise ValueError(f'Duración inconsistente: {path}')
    expected = {'chirp':'chirp','barras':'bars','tablero':'checkerboard','imagenes':'natural_images'}[protocol]
    for r in rows:
        if not r['protocol_name']:
            continue
        if r['protocol_name'] != expected or r['nd'] != 'nd4':
            raise ValueError(f'Protocolo inesperado: {reg}/{protocol}/{r}')
        r['within_recording'] = 0 <= r['start_event_sec'] < r['end_event_sec'] <= rec['duration']+1/rec['fs']
        for key in ('start','end'):
            if not np.isclose(float(r[key+'_event'])/rec['fs'], r[key+'_event_sec'], rtol=0,atol=1e-6):
                raise ValueError('Reloj en muestras y segundos incompatible')
    provenance = dict(spikes=str(rec['path'].relative_to(ROOT)), spikes_sha256=sha256(rec['path']),
        events=str(path.relative_to(ROOT)), events_sha256=sha256(path),
        raw_index=rec['raw'], annotations_from_identical_original=cargar()['muestras'][reg]['protocolos'][protocol]['eventos'].get('recuperado_de_original_identico',False),
        zero_duration_markers=sum(r['event_duration_sec']<=0 for r in rows if r['protocol_name']),
        out_of_recording_events=sum(r['start_event_sec']<0 or r['end_event_sec']>rec['duration']+1/rec['fs'] for r in rows if r['protocol_name']),
        annotated_intensities=sorted({r.get('intensity','no anotada') for r in rows if r['protocol_name']}))
    return rows, provenance


def preparar():
    config = cargar(verificar=True)
    samples = muestras()
    selected, inventory, annotations = {}, [], {}
    for protocol in PROTOCOLS:
        grouped = {}
        for reg in samples:
            rec = leer(reg, protocol)
            chirp = rec if protocol == 'chirp' else leer(reg, 'chirp')
            if rec['attrs']['source_result'] != chirp['attrs']['source_result']:
                raise ValueError(f'{reg}: los cuatro protocolos deben compartir sorting')
            nodos(rec, {}, chirp['attrs']['source_result'])
            rows, provenance = eventos(rec, protocol)
            annotations[reg, protocol] = rows
            groups = {}
            for r in rows:
                if not r['protocol_name'] or (protocol != 'chirp' and r['subevent_name'] != 'ON'):
                    continue
                if not r.get('within_recording',True):
                    continue
                if protocol in ('chirp','barras') and r['frame_errors']:
                    continue
                key = r['subevent_name'] if protocol == 'chirp' else r['extra_description']
                groups.setdefault(key, []).append(r)
            for rr in groups.values():
                rr.sort(key=lambda r:r['start_event_sec'])
                if len({r['repetition_name'] for r in rr}) != len(rr):
                    raise ValueError('Repeticiones duplicadas')
            grouped[reg] = groups
            inventory.append(dict(reg=reg, protocol=protocol, units=len(rec['spikes']),
                coordinates=config['muestras'][reg]['coordenadas'],
                duration_s=rec['duration'], eligible_trials={k:len(rr) for k,rr in groups.items()},
                annotated_frame_errors=sum(r['frame_errors'] for r in rows), **provenance))
        names = sorted(next(iter(grouped.values())))
        if any(sorted(g) != names for g in grouped.values()):
            raise ValueError('Condiciones distintas entre individuos')
        if len(names) != {'chirp':7,'barras':8,'tablero':1,'imagenes':1}[protocol] or protocol == 'chirp' and not {'ON','OFF','FREQ','AMP'} <= set(names):
            raise ValueError('Faltan condiciones')
        for reg in samples:
            selected[reg, protocol] = []
        for name in names:
            repeats = min(len(g[name]) for g in grouped.values())
            signatures = {(r['nd'],r['protocol_name'],r['extra_description'])
                          for g in grouped.values() for r in g[name]}
            if len(signatures) != 1:
                raise ValueError(f'Condición nominal variable: {protocol}/{name}')
            for field in ('intensity','protocol_spec'):
                known={r.get(field) for g in grouped.values() for r in g[name] if r.get(field)}
                if len(known)>1:
                    raise ValueError(f'Parámetro explícito variable: {field}/{protocol}/{name}')
            for k in range(repeats):
                cap = int(np.floor(min(g[name][k]['event_duration_sec'] for g in grouped.values())/.08+1e-9))
                for reg in samples:
                    selected[reg, protocol].append(dict(row=grouped[reg][name][k], capacity=cap))
    target = min(sum(e['capacity'] for e in ee) for ee in selected.values())
    for ee in selected.values():
        for e, blocks in zip(ee, repartir([e['capacity'] for e in ee], target)):
            e['duracion_s'] = int(blocks)*.08
        ee.sort(key=lambda e:e['row']['start_event_sec'])
    return samples, selected, inventory, annotations, target*.08


def indices(rec, rows):
    phases = {p:{r['repetition_name']:r for r in rows if r['protocol_name']=='chirp' and
        r['subevent_name']==p and not r['frame_errors'] and r.get('within_recording',True) and r['event_duration_sec']>=2} for p in ('ON','OFF')}
    common = phases['ON'].keys() & phases['OFF'].keys()
    result = {}
    def count(ts, intervals):
        return int(sum(np.diff(np.searchsorted(ts, [a,b],side='left'))[0] for a,b in intervals))
    def ratio(a,b):
        return (a-b)/(a+b) if a+b else None
    for unit,ts in rec['spikes'].items():
        out = dict(unidad=unit,repeticiones=len(common))
        for phase in phases:
            intervals = [(phases[phase][k]['start_event_sec'],phases[phase][k]['end_event_sec']) for k in sorted(common)]
            t=count(ts,[(a,a+.5) for a,b in intervals]); s=count(ts,[(a+.5,a+2) for a,b in intervals])
            out.update({f'spikes_{phase}':count(ts,intervals),f'T_{phase}':t,f'S_{phase}':s,
                f'TI_{phase}':ratio(t,s),f'exposicion_{phase}_s':sum(b-a for a,b in intervals)})
        out['PI']=ratio(out['spikes_ON'],out['spikes_OFF'])
        result[unit]=out
    return result


def nodos(rec, chirp_indices, chirp_source):
    if rec['attrs']['source_result'] != chirp_source:
        raise ValueError('IDs de unidades de sortings diferentes')
    path=ruta(cargar()['muestras'][rec['registro']]['coordenadas']['ruta'])
    with path.open(encoding='utf-8-sig', newline='') as stream:
        rows=list(csv.DictReader(stream))
    coords={f"temp_{int(r['Unit'].split('_')[-1])-1}":r for r in rows}
    if len(coords) != len(rows):
        raise ValueError(f'Coordenadas duplicadas: {path}')
    if any(not np.isfinite(float(r[k])) for r in rows for k in ('x','y','electrode')):
        raise ValueError(f'Coordenadas no finitas: {path}')
    return [dict(id=u,x=float(coords[u]['x']) if u in coords else None,
        y=float(coords[u]['y']) if u in coords else None,
        electrode=int(coords[u]['electrode']) if u in coords else None,
        chirp_available=u in chirp_indices, **chirp_indices.get(u,{})) for u in rec['spikes']]
