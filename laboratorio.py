#!/usr/bin/env python3
"""Entradas verificadas → redes → resumen → HTML sin conexión."""
import argparse
from datetime import datetime, timezone
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT/'scripts'))
from almacenamiento import guardar_json, sha256
from entradas import cargar, MANIFEST, PROTOCOLS, normalizar_genotipo
from duplicados import comprobar_duplicados, individuo_predeterminado

ACTIVE = ('actividad almacenamiento analisis_grupos analisis_navegador analisis_web metricas_procesadas estado_analisis cache_calculos correlacion_residual_comparable duplicados '
          'ensamblar entradas generar_set2 global_acumulado inferencia_temporal residual_acumulado '
          'residual_local resumen rutas segmentacion servidor set2_datos set2_metricas series_temporales').split()
TESTS = ('residual_local residual_acumulado temporal_fases global_acumulado').split()


def validar():
    from set2_datos import preparar
    from segmentacion import segmentos_eventos
    samples, selected, inventory, _, exposure = preparar()
    for (reg, protocol), events in selected.items():
        segmentos_eventos(events, protocol)
    print(f'{len(samples)} individuos · {len(inventory)} registros · {exposure:g} s comunes', flush=True)
    return exposure


def agregar(args):
    """Copia sólo las nueve entradas declaradas; revierte un registro incompatible."""
    import h5py
    if not args.id or Path(args.id).name != args.id or args.id in ('.', '..'):
        raise ValueError('El ID debe ser un nombre simple de carpeta')
    data = cargar() if MANIFEST.exists() else dict(version=1, muestras={})
    individual = args.individuo or individuo_predeterminado(args.id)
    comprobar_duplicados(data['muestras'], args.id, individual)
    source = args.carpeta.expanduser().resolve()
    dest = ROOT/'datos/originales'/args.id
    if dest.exists():
        raise ValueError(f'La carpeta de destino ya existe: {dest}')
    previous = MANIFEST.read_bytes() if MANIFEST.exists() else None
    genotype = normalizar_genotipo(args.genotipo, (s['genotipo'] for s in data['muestras'].values()))
    sample = dict(individuo=individual, genotipo=genotype, sexo=args.sexo,
                  edad_meses=args.edad, protocolos={})
    sources = {}
    for protocol, default in PROTOCOLS.items():
        raw = args.chirp_raw if protocol == 'chirp' else default
        spikes = source/(protocol+'.hdf5')
        if not spikes.exists():
            candidates = []
            for path in (source/'sorting').rglob('*.hdf5'):
                with h5py.File(path) as f:
                    if f.attrs.get('raw_index') == raw:
                        candidates.append(path)
            if len(candidates) != 1:
                raise ValueError(f'{protocol}: se requiere un HDF5 único para raw {raw}')
            spikes = candidates[0]
        events = source/(protocol+'.csv')
        if not events.exists():
            candidates = [p for p in (source/'sync'/f'datos{raw:04d}').glob('event_list*.csv')
                          if 'photodiode' not in p.name]
            if len(candidates) != 1:
                raise ValueError(f'{protocol}: falta un CSV único de eventos')
            events = candidates[0]
        sources[protocol] = (raw, spikes, events)
    coords = source/'coordenadas.csv'
    if not coords.exists():
        candidates = list(source.glob('*_unit_coordinates.csv'))
        if len(candidates) != 1:
            raise ValueError('Se requiere un CSV único de coordenadas')
        coords = candidates[0]
    comprobar_duplicados(data['muestras'], args.id, individual,
                         {protocol + '.hdf5': sha256(paths[1]) for protocol, paths in sources.items()})
    dest.mkdir(parents=True)

    def copiar(path, name):
        target = dest/name
        shutil.copyfile(path, target)
        return dict(ruta=target.relative_to(ROOT).as_posix(), sha256=sha256(target))

    try:
        sample['coordenadas'] = copiar(coords, 'coordenadas.csv')
        for protocol, (raw, spikes, events) in sources.items():
            sample['protocolos'][protocol] = dict(raw_index=raw,
                spikes=copiar(spikes, protocol+'.hdf5'), eventos=copiar(events, protocol+'.csv'))
        comprobar_duplicados(data['muestras'], args.id, individual,
                             {p + '.hdf5': value['spikes']['sha256'] for p, value in sample['protocolos'].items()})
        data['muestras'][args.id] = sample
        guardar_json(MANIFEST, data, pretty=True)
        exposure = validar()
    except BaseException:
        if previous is None:
            MANIFEST.unlink(missing_ok=True)
        else:
            MANIFEST.write_bytes(previous)
        shutil.rmtree(dest)
        raise
    print(f'Registrado {args.id}. Exposición común: {exposure:g} s. Ejecuta actualizar.', flush=True)


def exportar(args):
    dest = args.destino.expanduser().resolve()
    if dest.exists() or dest.is_relative_to(ROOT):
        raise ValueError('Usa una carpeta nueva fuera de proyecto_html')
    paths = ['laboratorio.py', 'abrir_laboratorio.py', 'abrir_laboratorio.sh', 'abrir_laboratorio.bat',
             'README.md', 'requirements.txt', '.gitignore',
             'entradas.json', 'src', 'index.html', 'informe_actual', 'ejemplos',
             '.github', 'docs/formato.md', 'datos/set2/explorador.json.gz',
             'datos/set2/plan.json', 'datos/set2/individuos', 'datos/manifiestos/ensamblado.json']
    paths += ['scripts/'+name+'.py' for name in ACTIVE]
    paths += ['pruebas/'+name+'.test.py' for name in TESTS]
    paths += ['pruebas/interfaz_temporal.test.js', 'pruebas/laboratorio.test.py',
              'pruebas/importacion.test.py', 'pruebas/importacion.test.js', 'pruebas/inicio.test.py',
              'pruebas/analisis.test.py', 'pruebas/analisis.test.js', 'pruebas/analisis_navegador.test.py']
    if (ROOT/'datos/analisis').exists():
        paths += ['datos/analisis']
    if (ROOT/'informe_set2/informe.html').exists():
        paths += ['informe_set2']
    if args.con_datos:
        cargar(verificar=True)
        paths += ['datos/originales']
    with tempfile.TemporaryDirectory(prefix='neuro-entrega-', dir=dest.parent) as temp:
        stage = Path(temp)/'proyecto'
        stage.mkdir()
        for relative in paths:
            source, target = ROOT/relative, stage/relative
            if not source.exists():
                raise ValueError(f'Falta {relative}; ejecuta html antes de exportar')
            target.parent.mkdir(parents=True, exist_ok=True)
            if source.is_dir():
                shutil.copytree(source, target, ignore=shutil.ignore_patterns('__pycache__', '*.pyc'))
            else:
                shutil.copy2(source, target)
        stage.rename(dest)
    print(f'Proyecto autónomo: {dest}', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    for command in ('validar', 'actualizar', 'html', 'pruebas'):
        sub.add_parser(command)
    analysis = sub.add_parser('analizar', help='Contrasta grupos desde la base procesada')
    analysis.add_argument('--forzar', action='store_true', help='Recalcula contrastes e IC95 aunque el informe esté vigente')
    server = sub.add_parser('servir', help='Abre el HTML con importación de carpetas y procesamiento local')
    server.add_argument('--puerto', type=int, default=8765)
    server.add_argument('--sin-abrir', action='store_true', help='No abre automáticamente el navegador')
    add = sub.add_parser('agregar', help='Registra una nueva preparación sin editar código')
    add.add_argument('--id', required=True)
    add.add_argument('--carpeta', type=Path, required=True)
    add.add_argument('--genotipo', type=normalizar_genotipo, required=True,
                     help='Nombre de un genotipo existente o nuevo')
    add.add_argument('--sexo', choices=['hembra', 'macho'], required=True)
    add.add_argument('--individuo', help='ID biológico; impide contar dos preparaciones como dos individuos')
    add.add_argument('--edad', type=float)
    add.add_argument('--chirp-raw', type=int, default=6)
    export = sub.add_parser('exportar', help='Crea la carpeta independiente para GitHub o entrega')
    export.add_argument('--destino', type=Path, required=True)
    export.add_argument('--con-datos', action='store_true', help='Incluye originales para entrega privada')
    args = parser.parse_args()
    if sys.flags.optimize:
        raise ValueError('Ejecuta Python sin -O para conservar las verificaciones científicas')
    for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
        os.environ[name] = '1'
    if args.command == 'servir':
        from servidor import servir
        servir(args.puerto, abrir=not args.sin_abrir)
        return
    work = ROOT/'.work'
    work.mkdir(exist_ok=True)
    lock = work/'bloqueo'
    try:
        lock.mkdir()
    except FileExistsError:
        raise ValueError('Existe .work/bloqueo. Si no hay otra ejecución activa, elimina esa carpeta vacía.') from None
    record = dict(comando=sys.argv[1:], inicio_utc=datetime.now(timezone.utc).isoformat(),
                  ejecutor_sha256=sha256(Path(__file__)),
                  python=platform.python_version(), codigo={n:sha256(ROOT/'scripts'/f'{n}.py') for n in ACTIVE})
    try:
        if args.command == 'agregar':
            agregar(args)
        elif args.command == 'validar':
            validar()
        elif args.command == 'actualizar':
            from generar_set2 import ejecutar
            ejecutar()
        elif args.command == 'html':
            from ensamblar import ensamblar
            ensamblar()
        elif args.command == 'analizar':
            from analisis_grupos import ejecutar
            ejecutar(ROOT, forzar=args.forzar)
            from ensamblar import ensamblar
            ensamblar()
        elif args.command == 'exportar':
            exportar(args)
        elif args.command == 'pruebas':
            for name in TESTS+['analisis', 'analisis_navegador', 'laboratorio', 'importacion', 'inicio']:
                subprocess.run([sys.executable, str(ROOT/'pruebas'/f'{name}.test.py')], check=True)
            subprocess.run(['node', str(ROOT/'pruebas/interfaz_temporal.test.js')], check=True)
            subprocess.run(['node', str(ROOT/'pruebas/importacion.test.js')], check=True)
            subprocess.run(['node', str(ROOT/'pruebas/analisis.test.js')], check=True)
        record['estado'] = 'correcto'
    except BaseException as exc:
        record.update(estado='error', error=str(exc))
        raise
    finally:
        record['fin_utc'] = datetime.now(timezone.utc).isoformat()
        record['dependencias'] = {}
        for name in ('numpy', 'scipy', 'h5py'):
            try:
                record['dependencias'][name] = importlib.metadata.version(name)
            except importlib.metadata.PackageNotFoundError:
                record['dependencias'][name] = None
        record['entradas_sha256'] = sha256(MANIFEST) if MANIFEST.exists() else None
        record['salidas'] = {p:sha256(ROOT/p) for p in ('index.html','datos/set2/explorador.json.gz') if (ROOT/p).exists()}
        guardar_json(work/'ejecuciones'/(datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S.%fZ')+'.json'), record, pretty=True)
        lock.rmdir()


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError, KeyError, ImportError, subprocess.CalledProcessError) as exc:
        sys.exit(f'ERROR: {exc}')
