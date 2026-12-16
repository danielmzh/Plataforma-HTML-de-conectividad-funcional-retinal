"""Resumen descriptivo de la cohorte cargada; no reutiliza inferencias históricas."""
import csv
from html import escape

from almacenamiento import guardar_json
from entradas import PROJECT


def generar(data):
    folder = PROJECT / 'informe_actual'
    folder.mkdir(exist_ok=True)
    rows = []
    for graph in data['graphs']:
        reg, protocol = graph['reg'], graph['protocol']
        n = len(data['nodes'][reg][protocol])
        for method in ('residual_BY', 'correlacion_cruzada'):
            edges = graph['static'].get(method)
            count = None if edges is None else len({tuple(sorted(e[:2])) for e in edges})
            rows.append(dict(muestra=reg, genotipo=data['samples'][reg]['genotipo'],
                sexo=data['samples'][reg]['sexo'], protocolo=protocol, condicion=graph['condition'],
                metodo=method, unidades=n, exposicion_s=graph['exposure'], aristas=count,
                densidad=None if count is None else count/(n*(n-1)/2)))
    with (folder/'redes.csv').open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    headers = ''.join(f'<th>{escape(k)}</th>' for k in rows[0])
    cells = ''.join('<tr>'+''.join(f'<td>{escape(str(v)) if v is not None else "—"}</td>'
                    for v in row.values())+'</tr>' for row in rows)
    historical = ('<p><a href="../informe_set2/informe.html">Informe estadístico histórico de 16 individuos</a>. '
                  'Sus contrastes y conclusiones corresponden únicamente a la cohorte original.</p>'
                  if (PROJECT/'informe_set2/informe.html').exists() else '')
    page = f'''<!doctype html><html lang="es"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>Resumen de la cohorte</title>
<style>body{{font:16px/1.5 system-ui;margin:2rem;color:#173144}}table{{border-collapse:collapse;font-size:.85rem}}
td,th{{padding:.5rem;border-bottom:1px solid #ccd;text-align:left}}.scroll{{overflow:auto}}</style>
<h1>Resumen de la cohorte · {len(data['samples'])} individuos</h1>
<p><a href="../index.html">Explorador</a> · <a href="redes.csv">Descargar tabla CSV</a></p>
<p>Exposición común: {data['config']['exposure_static_s']} s por individuo y protocolo.
Las filas son descriptivas; las condiciones de un individuo no son réplicas independientes.
«—» indica un método no estimable; cero indica que no se seleccionaron aristas.
La densidad es la fracción de pares únicos con arista. Las direcciones de barras aparecen por separado.</p>
<p>El global residual comparte el BY conjunto del último prefijo temporal. El local usa BH como sensibilidad.
Una arista representa asociación funcional; no demuestra causalidad, excitación ni inhibición.</p>
{historical}<div class="scroll"><table><thead><tr>{headers}</tr></thead><tbody>{cells}</tbody></table></div></html>'''
    (folder/'index.html').write_text(page, encoding='utf-8')
    guardar_json(folder/'cohorte.json', dict(samples=data['samples'], config=data['config']), pretty=True)
