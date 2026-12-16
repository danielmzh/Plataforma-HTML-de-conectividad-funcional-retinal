"""Cortes por eventos anotados, sin leer spikes ni calcular correlaciones."""
import math


def segmentos_eventos(events, protocol):
    segments = []
    for event in sorted(events, key=lambda e: e['row']['start_event_sec']):
        row = event['row']
        start, end = float(row['start_event_sec']), float(row['end_event_sec'])
        analysis_end = start + float(event['duracion_s'])
        if not all(math.isfinite(v) for v in (start, end, analysis_end)):
            raise ValueError('Tiempos de evento no finitos')
        if not 0 <= start < analysis_end <= end + 1e-6:
            raise ValueError('El intervalo de análisis debe pertenecer al evento')
        if segments and start < segments[-1]['end'] - 1e-6:
            raise ValueError('Los eventos temporales se superponen')
        phase = row.get('subevent_name', '')
        repetition = row.get('repetition_name', '')
        description = row.get('extra_description', '')
        name = 'Barra ' + description if protocol == 'barras' else phase or protocol
        segments.append(dict(index=len(segments), start=start, end=end,
                             analysis_start=start, analysis_end=analysis_end,
                             phase=phase, repetition=repetition, description=description,
                             label=' · '.join(v for v in (name, repetition) if v)))
    if not segments:
        raise ValueError('Se necesita al menos un evento seleccionado')
    return segments


def plan_desde_payload(payload):
    """Vista previa usando únicamente metadatos ya exportados."""
    rows = []
    for graph in payload['graphs']:
        stimuli = payload['stimuli'][graph['reg']][graph['protocol']]['events']
        events = []
        for start, end in graph['analysis_intervals']:
            matches = [e for e in stimuli if abs(e['start'] - start) < 1e-6
                       and e['end'] >= end - 1e-6]
            if len(matches) != 1:
                raise ValueError('No se puede asociar un intervalo a un único estímulo')
            e = matches[0]
            events.append(dict(duracion_s=end-start, row=dict(
                start_event_sec=e['start'], end_event_sec=e['end'],
                subevent_name=e['phase'], repetition_name=e['repetition'],
                extra_description=e['description'])))
        segments = segmentos_eventos(events, graph['protocol'])
        rows.append(dict(reg=graph['reg'], protocol=graph['protocol'],
                         condition=graph['condition'], cuts=len(segments), segments=segments))
    return rows
