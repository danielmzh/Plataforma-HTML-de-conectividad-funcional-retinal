"""Métricas por individuo: pares únicos y denominadores por tipo celular.

Plan fijado en código antes de contrastar etiquetas. Las direcciones de barras
se promedian con igual peso. Los cortes no son réplicas biológicas.
"""
import numpy as np

INDICES = ('PI','TI_ON','TI_OFF')
TYPE_NAMES = {'PI':('OFF','ON–OFF','ON'), 'TI_ON':('Sostenida','Intermedia','Transiente'),
              'TI_OFF':('Sostenida','Intermedia','Transiente')}
CUTS = (-.33,.33)


def clases(nodes, index):
    return np.array([-1 if not n.get('chirp_available') or n.get(index) is None else
        0 if n[index]<CUTS[0] else 2 if n[index]>CUTS[1] else 1 for n in nodes])


def densidades(nodes, edges):
    if edges is None:
        return {}
    n=len(nodes)
    unique={(min(e[0],e[1]),max(e[0],e[1])) for e in edges if e[0]!=e[1]}
    counts=np.zeros(n,int)
    for a,b in unique:
        counts[a]+=1; counts[b]+=1
    out={'densidad':len(unique)/(n*(n-1)/2),'aisladas':float(np.mean(counts==0))}
    for index in INDICES:
        cc=clases(nodes,index)
        for a in range(3):
            na=int(np.sum(cc==a))
            for b in range(a,3):
                nb=int(np.sum(cc==b));possible=na*(na-1)//2 if a==b else na*nb
                hits=sum((cc[i]==a and cc[j]==b) or (cc[i]==b and cc[j]==a) for i,j in unique)
                out[f'{index}:{a}-{b}']=hits/possible if possible else None
    return out


def resumen_grafo(graph, nodes, stats):
    result={}
    def add(view,values):
        result.update({f'{view}/{k}':v for k,v in values.items()})
    add('global',densidades(nodes,graph['static'].get('residual_BY')))
    add('cruzada',densidades(nodes,graph['static'].get('correlacion_cruzada')))
    frames=graph['temporal_cumulative_frames']
    if frames:
        add('acumulado_final',densidades(nodes,frames[-1]['edges'].get('residual_acumulado_BY')))
    rows=[densidades(nodes,f['edges'].get('residual_local_BH')) for f in graph['temporal_phase_frames']]
    valid=[r for r in rows if r]
    if valid:
        for metric in valid[0]:
            values=[r[metric] for r in valid if r[metric] is not None]
            result[f'fase_media/{metric}']=float(np.mean(values)) if values else None
        result['fase_media/fraccion_fases_con_aristas']=float(np.mean([r['densidad']>0 for r in valid]))
        result['fase_media/densidad_BY_referencia']=float(np.mean([f['by_reference_count']/(len(nodes)*(len(nodes)-1)/2)
            for f in graph['temporal_phase_frames'] if f['edges']]))
    if stats is not None:
        result['global/media_abs_r']=float(np.mean(np.abs(stats['r'])))
        result['global/media_r']=float(np.mean(stats['r']))
    return result


def resumir_individuo(reg, nodes_by_protocol, graphs, raw_summaries, rates):
    metrics={}
    for protocol in nodes_by_protocol:
        nodes=nodes_by_protocol[protocol]
        metrics[f'{protocol}/tecnica/unidades']=len(nodes)
        metrics[f'{protocol}/tecnica/tasa_media_hz']=rates[protocol]
        rows=[raw_summaries[g['condition']] for g in graphs if g['protocol']==protocol]
        if not rows:
            continue
        for key in sorted(set().union(*(r.keys() for r in rows))):
            values=[r.get(key) for r in rows]
            # El promedio del protocolo exige TODAS sus condiciones estimables.
            metrics[f'{protocol}/{key}']=float(np.mean(values)) if all(v is not None for v in values) else None
        if protocol=='chirp':
            for graph in graphs:
                if graph['protocol']=='chirp':
                    for phase,condition in graph.get('chirp_conditions',{}).items():
                        for key,value in raw_summaries[phase].items():
                            metrics[f'chirp_{phase}/{key}']=value
    chirp_nodes=nodes_by_protocol['chirp']
    for index in INDICES:
        cc=clases(chirp_nodes,index);valid=cc>=0
        vv=[n[index] for n in chirp_nodes if n.get(index) is not None]
        metrics[f'celular/{index}/media']=float(np.mean(vv)) if vv else None
        metrics[f'celular/{index}/sin_respuesta']=float(np.mean(~valid))
        for k in range(3):
            metrics[f'celular/{index}/fraccion_{k}']=float(np.mean(cc[valid]==k)) if np.any(valid) else None
    return metrics


def familia(key):
    """Familias exploratorias preespecificadas; BY es el criterio principal."""
    protocol,view,metric=key.split('/')
    if view=='tecnica':
        return 'tecnica'
    if protocol=='celular':
        return 'principal'
    if protocol in ('chirp','barras','imagenes') and (
        metric=='densidad' and view in ('global','acumulado_final','fase_media') or
        metric=='media_abs_r' and view=='global'):
        return 'principal'
    if protocol=='tablero' and view=='cruzada' and metric=='densidad':
        return 'principal'
    return 'ampliada'
