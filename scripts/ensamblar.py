"""Reconstruye index.html sin dependencias ni acceso a los datos originales."""
import json
import base64
import gzip
from collections import Counter
from rutas import PROJECT, PAYLOAD, DEST, MANIFESTS
from almacenamiento import guardar_json, sha256


def ensamblar():
    set2=PROJECT/'datos/set2/explorador.json.gz'
    if set2.exists():
        source = set2
        with gzip.open(source,'rt',encoding='utf-8') as stream:
            data=json.load(stream)
    elif PAYLOAD.exists():
        source = PAYLOAD
        data = json.loads(PAYLOAD.read_text())
    else:
        source = None
        data = dict(version=1, config={}, samples={}, nodes={}, graphs=[])
    for graph in data['graphs']:
        for frame in graph.get('residual_repetition_frames', []):
            if frame.get('selection', {}).get('correction') != 'BY':
                raise ValueError('Primero ejecuta scripts/actualizar_by.py para retirar la selección sin BY.')
    if data['samples']:
        from resumen import generar
        generar(data)
    raw = '' if source==set2 else json.dumps(data, ensure_ascii=False, allow_nan=False, separators=(',', ':')).replace('<', '\\u003c')
    page = (PROJECT/'src/interfaz.html').read_text()
    from analisis_navegador import preparar as preparar_navegador
    page = page.replace('__BROWSER_ANALYSIS_CONFIG__', preparar_navegador(PROJECT, data, source))
    page = page.replace('__BROWSER_ANALYSIS_WORKER__', (PROJECT/'src/analisis_worker.js').read_text())
    page = page.replace('__BROWSER_ANALYSIS_APPLICATION__', (PROJECT/'src/analisis_navegador.js').read_text())
    from estado_analisis import publico
    analysis = json.dumps(publico(PROJECT), ensure_ascii=False, allow_nan=False, separators=(',', ':')).replace('<', '\\u003c')
    page = page.replace('__ANALYSIS_DATA__', analysis)
    page = page.replace('__ANALYSIS_APPLICATION__', (PROJECT/'src/analisis.js').read_text())
    app=(PROJECT/'src/aplicacion.js').read_text()
    if source==set2:
        raw=base64.b64encode(source.read_bytes()).decode('ascii')
        app="""(async()=>{
const element=document.getElementById('neuro-data');
const bytes=Uint8Array.from(atob(element.textContent.trim()),c=>c.charCodeAt(0));
element.textContent=await new Response(new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'))).text();
"""+app+"\n})().catch(error=>{document.getElementById('methodNote').textContent='No se pudo cargar el explorador: '+error.message;console.error(error);});"
        if data['config'].get('temporal_final_matches_global'):
            page=page.replace('En Resultado global, cada tipo ofrece BH como selección inicial y BY para comparar; el registro completo conserva BY.',
                'En Resultado global, Pearson residual · BY es la selección inicial y coincide exactamente con el último corte de Temporal acumulado. En tipos de chirp, BH queda como alternativa de sensibilidad y puede seleccionar otras aristas.')
    from html import escape
    groups=Counter((s['genotipo'],s['sexo']) for s in data['samples'].values())
    summary=' · '.join(f'{escape(g)} {escape(s)}: {n}' for (g,s),n in sorted(groups.items()))
    genotypes = sorted({'WT', '5xFAD'} | {s['genotipo'] for s in data['samples'].values()})
    page=page.replace('__GENOTYPES__', ''.join(f'<option value="{escape(g)}"></option>' for g in genotypes))
    if data['samples']:
        summary_html = (
            '<section class="card" id="databaseSummary"><h2>Resumen de la base de datos</h2>'
            f'<p><strong>{len(data["samples"])} individuos.</strong> {summary}. '
            f'Exposición común: {data["config"].get("exposure_static_s", "—")} s por individuo y protocolo. '
            '<a href="informe_actual/index.html">Ver resumen y descargar tablas</a>.</p></section>'
        )
    else:
        summary_html = (
            '<section class="card" id="databaseSummary"><h2>Resumen de la base de datos</h2>'
            '<p><strong>0 individuos.</strong> Base lista para importar preparaciones desde el laboratorio local.</p></section>'
        )
    page=page.replace('__SUMMARY__', summary_html)
    page=page.replace('__FOOTER__', f'Proyecto HTML autónomo · {len(data["samples"])} individuos · {len(data["graphs"])} condiciones base.')
    for token, value in [('__PAYLOAD__', raw),
                         ('__APPLICATION__', app),
                         ('__IMPORT_APPLICATION__', (PROJECT/'src/importacion.js').read_text())]:
        page = page.replace(token, value)
    temporary = DEST.with_suffix('.html.tmp')
    temporary.write_text(page)
    temporary.replace(DEST)
    guardar_json(MANIFESTS/'ensamblado.json', dict(
        resultado_sha256=sha256(source) if source is not None else 'vacio', html_sha256=sha256(DEST),
        fuentes={p.name: sha256(p) for p in sorted((PROJECT/'src').iterdir()) if p.is_file()}), pretty=True)
    guardar_json(MANIFESTS/'catalogo.json', dict(version=data['version'],
        resultado=str(source.relative_to(PROJECT)) if source is not None else None,
        condiciones=[dict(preparacion=g['reg'], protocolo=g['protocol'], condicion=g['condition'],
            neuronas=len(data['nodes'][g['reg']][g['protocol']]),
            aristas_globales={method: len(edges) for method,edges in g['static'].items()},
            condiciones_chirp={phase: dict(aristas=(len(c['static']['residual_'+c['selection']['correction']])
                if 'residual_'+c['selection']['correction'] in c['static'] else None),
                aristas_por_metodo={method:len(edges) for method,edges in c['static'].items()},
                correccion_predeterminada=c['selection']['correction'],
                exposicion_s=c['exposure'], repeticiones=c['reference']['trials'],
                pendiente=c['static_pending'], cortes_acumulativos=len(c.get('temporal_cumulative_frames',c['frames'])))
                for phase,c in g.get('chirp_conditions', {}).items()},
            vistas={name: dict(cortes=len(g.get(field, [])),
                    aristas=sum(len(edges) for frame in g.get(field, []) for edges in frame['edges'].values()))
                    for name, field in (('temporal', 'temporal_cumulative_frames'), ('phase', 'temporal_phase_frames'))})
            for g in data['graphs']]), pretty=True)
    print(DEST)


if __name__ == '__main__':
    ensamblar()
