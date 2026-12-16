"""Calcula las muestras de entradas.json con tres vistas y checkpoints por firma."""
import argparse
import gzip
import io
import json
import shutil
import sys
import time
import importlib.metadata
from pathlib import Path

import numpy as np
from scipy.stats import false_discovery_control

from set2_datos import ROOT, META, PROTOCOLS, preparar, leer, indices, nodos, actividad
from set2_metricas import resumen_grafo, resumir_individuo
from segmentacion import segmentos_eventos
from series_temporales import inferir_series, CONTRACT as TEMPORAL_CONTRACT
from residual_acumulado import calcular_prefijo
from inferencia_temporal import CruzadaAcumulativa
from almacenamiento import guardar_json, sha256
from cache_calculos import identity
from global_acumulado import compartir_resultado_final, configurar

OUT=ROOT/'datos/set2'
SCRATCH=OUT.parent/'cache/set2'
CONTRACT='set2_shared_global_final_joint_BY_v2'
CODE_FILES=('generar_set2.py','set2_datos.py','set2_metricas.py','series_temporales.py',
    'residual_local.py','residual_acumulado.py','inferencia_temporal.py','segmentacion.py','global_acumulado.py',
    'actividad.py','entradas.py','correlacion_residual_comparable.py','cache_calculos.py','almacenamiento.py')


def guardar_gz(path, value):
    path.parent.mkdir(parents=True,exist_ok=True)
    temporary=path.with_suffix('.tmp')
    with temporary.open('wb') as stream:
        with gzip.GzipFile(filename='',fileobj=stream,mode='wb',compresslevel=6,mtime=0) as compressed:
            with io.TextIOWrapper(compressed,encoding='utf-8') as text:
                json.dump(value,text,ensure_ascii=False,allow_nan=False,separators=(',',':'))
    temporary.replace(path)
    if path.parent.name=='individuos':
        guardar_json(path.with_suffix('.sha256.json'),dict(sha256=sha256(path)))


def leer_gz(path):
    with gzip.open(path,'rt',encoding='utf-8') as f:
        return json.load(f)


def edges(stats, q, n, matrix=False):
    i,j=np.triu_indices(n,1)
    result=[]
    for k in np.flatnonzero(q<=.05):
        a,b=int(i[k]),int(j[k])
        r=stats['r'][a,b] if matrix else stats['r'][k]
        lag=float(stats['lags'][a,b]) if 'lags' in stats else None
        if lag is not None and lag<0:
            a,b=b,a
        result.append([a,b,round(float(r),8),lag is not None and lag!=0,
            abs(lag) if lag is not None else None,float(stats['p'][k]),float(q[k])])
    return result


def seleccion(n, method, test):
    return dict(type=method,correction=method,alpha=.05,family='all_pairs_current_individual_condition',
        family_size=n*(n-1)//2,test=test,contract=CONTRACT,bin_s=.02,jitter_s=.04,
        p_computation='conservative_Hoeffding_bound' if test=='conditional_prefix_residual_covariance' else 'exact_binomial',
        fdr_assumption='arbitrary_dependence_with_valid_p' if method=='BY' else 'independence_or_PRDS_unverified')


_PROGRESS_STATE = {'ts': 0.0, 'tty_len': 0}


def _limpiar_barra():
    if _PROGRESS_STATE['tty_len'] and sys.stdout.isatty():
        sys.stdout.write('\r' + ' ' * _PROGRESS_STATE['tty_len'] + '\r')
        sys.stdout.flush()
        _PROGRESS_STATE['tty_len'] = 0


def _log(*args, **kwargs):
    _limpiar_barra()
    kwargs.setdefault('flush', True)
    print(*args, **kwargs)


def reportar_progreso(pct, etiqueta, t0, force=False):
    pct = max(0.0, min(100.0, float(pct)))
    now = time.monotonic()
    if not force and pct < 100.0 and (now - _PROGRESS_STATE['ts']) < 0.25:
        return
    _PROGRESS_STATE['ts'] = now
    secs = int(max(0.0, now - t0))
    tiempo = f'{secs // 60:02d}:{secs % 60:02d}'
    if sys.stdout.isatty():
        filled = int(round(20 * pct / 100.0))
        bar = '█' * filled + '░' * (20 - filled)
        line = f'\r[{bar}] {int(round(pct)):3d}% · {etiqueta} · {tiempo}'
        pad = max(0, _PROGRESS_STATE['tty_len'] - len(line) + 1)
        sys.stdout.write(line + (' ' * pad))
        if pct >= 100.0:
            sys.stdout.write('\n')
            _PROGRESS_STATE['tty_len'] = 0
        else:
            _PROGRESS_STATE['tty_len'] = len(line) - 1
        sys.stdout.flush()
    else:
        print(f'PROGRESO {pct:.1f} {etiqueta} · {tiempo}', flush=True)


def objetivo(reg, protocol, condition, events, pieces, nodes, chirp_phase=False, on_progress=None):
    t=time.monotonic();n=len(nodes)
    segments=segmentos_eventos(events,protocol)
    intervals=[[s['analysis_start'],s['analysis_end']] for s in segments]
    graph=dict(reg=reg,protocol=protocol,condition=condition,model_nodes=[],temporal_nodes=[n['id'] for n in nodes],
        analysis_intervals=intervals,static={},static_pending=False,reasons={},frames=[],
        exposure=round(sum(len(X)*.02 for X in pieces),8),analysis_contract=CONTRACT,
        reference=dict(type='prefix_phase_trial_mean',trials=len(pieces),analysis_intervals=intervals))
    cumulative,local=inferir_series(segments,pieces,[node['id'] for node in nodes],SCRATCH/reg,on_progress=on_progress)
    graph.update(temporal_cumulative_frames=cumulative,temporal_phase_frames=local)
    stats,reference,reason=calcular_prefijo(segments,pieces,len(pieces)-1)
    graph['reference']=reference
    graph['selection']=seleccion(n,'BY','conditional_prefix_residual_covariance')
    graph['selections']={}
    methods=('BY','BH') if chirp_phase else ('BY',)
    for correction in methods:
        method='residual_'+correction
        graph['selections'][method]=seleccion(n,correction,'conditional_prefix_residual_covariance')
        if reason:
            graph['reasons'][method]=reason
        else:
            q=false_discovery_control(stats['p'],method=correction.lower())
            graph['static'][method]=edges(stats,q,n)
    if chirp_phase:
        graph['selection']=graph['selections']['residual_BH']
        matrix=np.eye(n)
        i,j=np.triu_indices(n,1);matrix[i,j]=stats['r'];matrix[j,i]=stats['r']
        # Variación residual por unidad, sin confundir r=0 con no estimable.
        maxlen=max(len(x) for x in pieces)
        total=np.zeros((maxlen,n));counts=np.zeros(maxlen)
        for x in pieces:
            total[:len(x)]+=x;counts[:len(x)]+=1
        mean=total/counts[:,None]
        variance=sum(np.sum((x-mean[:len(x)])**2,axis=0) for x in pieces)
        valid=variance>1e-12
        matrix[~valid,:]=0;matrix[:,~valid]=0
        graph['residual_matrix']=dict(values=matrix.round(6).tolist(),estimable=valid.tolist(),bin_s=.02,
            selection='none',scope='all_trials_current_phase')
    else:
        cross=CruzadaAcumulativa(pieces).calculate([len(x) for x in pieces])
        q=false_discovery_control(cross['p'],method='by')
        graph['static']['correlacion_cruzada']=edges(cross,q,n,matrix=True)
        graph['selections']['correlacion_cruzada']=dict(seleccion(n,'BY','conditional_cross_correlation'),
            lags_ms=list(range(-100,101,20)),lag_correction='Bonferroni_11')
    compartir_resultado_final(graph)
    summary=resumen_grafo(graph,nodes,None if reason else stats)
    _log(reg,protocol,condition,'global',len(graph['static'].get('residual_BY',[])),
        'fases',sum(bool(f['edges'].get('residual_local_BH')) for f in local),
        f'{time.monotonic()-t:.1f}s')
    return graph,summary


def _peso_condiciones(selected_reg):
    total = 0
    for protocol, events in selected_reg.items():
        if protocol == 'barras':
            total += len(events)
        else:
            total += len(events)
            if protocol == 'chirp':
                for phase in ('ON', 'OFF', 'FREQ', 'AMP'):
                    total += sum(1 for e in events if e['row']['subevent_name'] == phase)
    return max(1, total)


def ejecutar(only=None):
    t0=time.monotonic()
    _PROGRESS_STATE['ts'] = 0.0
    _PROGRESS_STATE['tty_len'] = 0
    reportar_progreso(0.0,'Preparando entradas...',t0,force=True)
    samples,selected,inventory,annotations,exposure=preparar()
    code={name:sha256(Path(__file__).with_name(name)) for name in CODE_FILES}
    versions={name:importlib.metadata.version(name) for name in ('numpy','scipy','h5py')}
    signatures={reg:identity(CONTRACT,code,versions,samples[reg],[r for r in inventory if r['reg']==reg],
        {p:selected[reg,p] for p in PROTOCOLS}) for reg in samples}
    plan=dict(contract=CONTRACT,exposure_s=exposure,samples=samples,
        inventory=inventory,code=code,versions=versions,metadata_sha256=sha256(META),signatures=signatures)
    global SCRATCH
    SCRATCH=OUT.parent/'cache'/identity(code,versions)
    if not (OUT/'plan.json').exists() or json.loads((OUT/'plan.json').read_text())!=plan:
        guardar_json(OUT/'plan.json',plan,pretty=True)
    if only and not set(only) <= samples.keys():
        raise ValueError('Individuos desconocidos: '+str(set(only)-samples.keys()))
    target_regs=[reg for reg in samples if not only or reg in only]
    total_regs=max(1,len(target_regs))
    all_results=[]
    for idx_reg,reg in enumerate(target_regs):
        base_pct=92.0*idx_reg/total_regs
        span_pct=92.0/total_regs
        dest=OUT/'individuos'/f'{reg}.json.gz'
        try:
            fingerprint=json.loads(dest.with_suffix('.sha256.json').read_text())
            result=leer_gz(dest) if fingerprint['sha256']==sha256(dest) else {}
        except (OSError,ValueError,KeyError,EOFError):
            result={}
        if result.get('signature')==signatures[reg]:
            _log('Checkpoint verificado',reg)
            reportar_progreso(base_pct+span_pct,f'{reg} · checkpoint verificado',t0,force=True)
            all_results.append(result);continue
        total_cuts=_peso_condiciones({p:selected[reg,p] for p in PROTOCOLS})
        done_cuts=0
        nodes_by_protocol={};graphs=[];summaries={};rates={};stimuli={}
        chirp=leer(reg,'chirp');ii=indices(chirp,annotations[reg,'chirp'])
        for protocol in PROTOCOLS:
            rec=chirp if protocol=='chirp' else leer(reg,protocol)
            nodes_by_protocol[protocol]=nodes=nodos(rec,ii,chirp['attrs']['source_result'])
            events=selected[reg,protocol]
            pieces=[actividad(rec,[e]).reshape(-1,len(nodes)) for e in events]
            spike_count=sum(sum(np.diff(np.searchsorted(ts,[e['row']['start_event_sec'],
                e['row']['start_event_sec']+e['duracion_s']],side='left'))[0] for e in events)
                for ts in rec['spikes'].values())
            rates[protocol]=float(spike_count/(exposure*len(nodes)))
            stimuli[protocol]=dict(original_frames_available=False,events=[dict(
                start=r['start_event_sec'],end=r['end_event_sec'],phase=r['subevent_name'],
                repetition=r['repetition_name'],description=r['extra_description'])
                for r in annotations[reg,protocol] if r['protocol_name'] and r.get('within_recording',True)])
            names=sorted({e['row']['extra_description'] for e in events}) if protocol=='barras' else ['completo']
            for name in names:
                ids=[k for k,e in enumerate(events) if protocol!='barras' or e['row']['extra_description']==name]
                cond_cuts=max(1,len(ids))
                def make_cb(p_name, c_name, base_c, n_c):
                    def _cb(done_i, total_i):
                        frac=(base_c+n_c*(done_i/max(1,total_i)))/total_cuts
                        reportar_progreso(base_pct+span_pct*frac,f'{reg} · {p_name} {c_name} ({done_i}/{total_i} cortes)',t0,force=(done_i==total_i))
                    return _cb
                reportar_progreso(base_pct+span_pct*(done_cuts/total_cuts),f'{reg} · {protocol} {name} (0/{cond_cuts} cortes)',t0,force=True)
                graph,summary=objetivo(reg,protocol,name,[events[k] for k in ids],[pieces[k] for k in ids],nodes,on_progress=make_cb(protocol,name,done_cuts,cond_cuts))
                done_cuts+=cond_cuts
                graphs.append(graph);summaries[name if protocol=='barras' else protocol]=summary
                if protocol=='chirp':
                    graph['chirp_conditions']={}
                    for phase in ('ON','OFF','FREQ','AMP'):
                        ids=[k for k,e in enumerate(events) if e['row']['subevent_name']==phase]
                        p_cuts=max(1,len(ids))
                        reportar_progreso(base_pct+span_pct*(done_cuts/total_cuts),f'{reg} · chirp {phase} (0/{p_cuts} cortes)',t0,force=True)
                        target,summary=objetivo(reg,protocol,phase,[events[k] for k in ids],[pieces[k] for k in ids],nodes,True,on_progress=make_cb('chirp',phase,done_cuts,p_cuts))
                        done_cuts+=p_cuts
                        graph['chirp_conditions'][phase]=target;summaries[phase]=summary
        mapped={g['condition']:summaries[g['condition'] if g['protocol']=='barras' else g['protocol']] for g in graphs}
        # Las condiciones 'completo' se repiten entre protocolos: pasar claves únicas.
        raw={}
        for g in graphs:
            key=g['condition'] if g['protocol']=='barras' else g['protocol']
            raw[key]=summaries[key]
        metrics={}
        for protocol in PROTOCOLS:
            subset=[dict(g,condition=protocol if g['condition']=='completo' else g['condition']) for g in graphs if g['protocol']==protocol]
            current=resumir_individuo(reg,{protocol:nodes_by_protocol[protocol],**({'chirp':nodes_by_protocol['chirp']} if protocol!='chirp' else {})},
                subset,{**raw,**{p:summaries[p] for p in ('ON','OFF','FREQ','AMP')}},rates)
            metrics.update({k:v for k,v in current.items() if k.startswith(protocol+'/') or k.startswith('celular/') or protocol=='chirp' and k.startswith('chirp_')})
        result=dict(reg=reg,signature=signatures[reg],sample=samples[reg],nodes=nodes_by_protocol,
            graphs=graphs,metrics=metrics,stimuli=stimuli)
        guardar_gz(dest,result)
        shutil.rmtree(SCRATCH/reg,ignore_errors=True)
        all_results.append(result)
        _log('GUARDADO',reg,'métricas',len(metrics),'MB',round(dest.stat().st_size/1e6,2))
        reportar_progreso(base_pct+span_pct,f'{reg} · guardado',t0,force=True)
    if len(all_results)==len(samples):
        reportar_progreso(92.0,'Guardando base procesada...',t0,force=True)
        payload=dict(version=15,samples=samples,nodes={r['reg']:r['nodes'] for r in all_results},
            graphs=[g for r in all_results for g in r['graphs']],pilot={},
            stimuli={r['reg']:r['stimuli'] for r in all_results},config=dict(
                dataset='laboratorio',report_href='informe_actual/index.html',analysis_contract=CONTRACT,views=['static','temporal','phase'],bin_s=.02,
                board=dict(x_min=-75,x_max=1575,y_min=-75,y_max=1575),
                exposure_static_s=exposure,temporal_schedule='stimulus_events',temporal_contract=TEMPORAL_CONTRACT,
                chirp_condition_methods=['residual_BH','residual_BY'],
                chirp_condition_labels={'ON':'ON · encendido','OFF':'OFF · apagado','FREQ':'Frecuencia','AMP':'Amplitud'},
                PI='(spikes_ON-spikes_OFF)/(spikes_ON+spikes_OFF)',TI='(T-S)/(T+S)',T_s=[0,.5],S_s=[.5,2],
                static_test='conditional_prefix_residual_covariance',metadata_source=str(META.relative_to(ROOT))))
        configurar(payload)
        guardar_gz(OUT/'explorador.json.gz',payload)
        reportar_progreso(94.0,'Calculando comparaciones estadísticas...',t0,force=True)
        from analisis_grupos import ejecutar as analizar_grupos
        analizar_grupos()
        reportar_progreso(97.0,'Ensamblando interfaz HTML...',t0,force=True)
        from ensamblar import ensamblar
        ensamblar()
    reportar_progreso(100.0,'Completado',t0,force=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--individuos',nargs='+')
    args=parser.parse_args();ejecutar(args.individuos)
