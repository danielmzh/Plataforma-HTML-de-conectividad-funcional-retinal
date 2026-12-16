"""Puente HTTP local: selección de carpetas → agregar → actualizar → HTML."""
from collections import deque
from contextlib import contextmanager
from functools import partial
import hashlib
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
import json
import math
import os
from pathlib import Path
import secrets
import shutil
import subprocess
import sys
import tempfile
import threading
import time
from urllib.parse import parse_qs, urlsplit
from urllib.request import build_opener, ProxyHandler, Request
import webbrowser
from almacenamiento import sha256
from entradas import normalizar_genotipo
from duplicados import comprobar_duplicados, EntradaDuplicada, individuo_predeterminado

ROOT = Path(__file__).resolve().parents[1]
FILES = {'coordenadas.csv'} | {p + ext for p in
    ('chirp', 'barras', 'tablero', 'imagenes') for ext in ('.hdf5', '.csv')}


def proyecto_id(root):
    return hashlib.sha256(str(Path(root).resolve()).encode('utf-8')).hexdigest()


def servidor_activo(root=ROOT):
    """Reconoce sólo un servidor local de esta misma carpeta."""
    try:
        record = json.loads((Path(root) / '.work/servidor.json').read_text(encoding='utf-8'))
        url = record['url']
        if not isinstance(url, str):
            return None
        parsed = urlsplit(url)
        if (parsed.scheme != 'http' or parsed.hostname != '127.0.0.1' or not parsed.port or
                parsed.username or parsed.password or parsed.path != '/' or parsed.query or parsed.fragment):
            return None
        opener = build_opener(ProxyHandler({}))
        with opener.open(Request(url + 'api/estado'), timeout=1) as stream:
            state = json.load(stream)
        if state.get('servicio') == 'retina-laboratorio' and state.get('proyecto_id') == proyecto_id(root):
            return url
    except (OSError, ValueError, KeyError, TypeError):
        pass
    return None


@contextmanager
def bloqueo_servidor(root=ROOT):
    """El sistema libera el bloqueo incluso si el proceso se interrumpe."""
    work = Path(root) / '.work'
    work.mkdir(exist_ok=True)
    with (work / 'servidor.lock').open('a+b') as lock:
        try:
            if os.name == 'nt':
                import msvcrt
                lock.write(b'0')
                lock.flush()
                lock.seek(0)
                msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            raise ValueError('El laboratorio de esta carpeta ya está abierto. Usa «Abrir laboratorio» para volver a la página.') from None
        try:
            yield
        finally:
            if os.name == 'nt':
                lock.seek(0)
                msvcrt.locking(lock.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                fcntl.flock(lock.fileno(), fcntl.LOCK_UN)


class Importador:
    def __init__(self, root):
        self.root = Path(root)
        self.token = secrets.token_urlsafe(32)
        self.lock = threading.RLock()
        self.job = None
        self.stage = None
        self.files = set()
        self.lines = deque(maxlen=160)
        self.cerrando = False

    def limpiar(self):
        if self.stage:
            shutil.rmtree(self.stage, ignore_errors=True)
            self.stage = None

    def muestras(self):
        manifest = self.root / 'entradas.json'
        return json.loads(manifest.read_text(encoding='utf-8'))['muestras'] if manifest.exists() else {}

    def estado(self):
        with self.lock:
            if self.job and self.job['estado'] == 'subiendo' and time.monotonic() - self.touched > 1800:
                self.job.update(estado='error', mensaje='La transferencia caducó. Selecciona la carpeta otra vez.')
                self.limpiar()
            samples = self.muestras()
            return dict(servicio='retina-laboratorio', proyecto_id=proyecto_id(self.root),
                        token=self.token, muestras=list(samples),
                        genotipos=sorted({'WT', '5xFAD'} | {s['genotipo'] for s in samples.values()}),
                        tarea=dict(self.job, log='\n'.join(self.lines)) if self.job else None)

    def iniciar(self, data, recalcular=False, analizar=False):
        with self.lock:
            recalcular = recalcular or analizar
            self.estado()
            if self.cerrando:
                raise ValueError('El laboratorio se está cerrando. Vuelve a abrir el acceso.')
            if self.job and self.job['estado'] in ('subiendo', 'procesando'):
                raise ValueError('Ya hay una importación o cálculo en curso.')
            if (self.root / '.work/bloqueo').exists():
                raise ValueError('Hay otro proceso del laboratorio activo (.work/bloqueo).')
            if analizar and not (self.root/'datos/set2/explorador.json.gz').exists():
                raise ValueError('Primero importa una preparación para crear la base procesada.')
            if not recalcular:
                reg = data.get('id', '')
                if not isinstance(reg, str) or not reg or Path(reg).name != reg or reg in ('.', '..') or '\\' in reg:
                    raise ValueError('El ID debe ser un nombre simple de carpeta.')
                individual = data.get('individuo') or individuo_predeterminado(reg)
                if not isinstance(individual, str) or not individual.strip():
                    raise ValueError('El individuo biológico debe tener un ID.')
                samples = self.muestras()
                comprobar_duplicados(samples, reg, individual, data.get('huellas'))
                if data.get('sexo') not in ('hembra', 'macho'):
                    raise ValueError('Selecciona el sexo.')
                genotype = normalizar_genotipo(data.get('genotipo'), (s['genotipo'] for s in samples.values()))
                raw, age = data.get('chirp_raw', 6), data.get('edad')
                if type(raw) is not int or not 1 <= raw <= 9999:
                    raise ValueError('El raw de chirp debe ser un entero entre 1 y 9999.')
                if age is not None and (type(age) not in (int, float) or not math.isfinite(age) or age < 0):
                    raise ValueError('La edad debe ser un número finito mayor o igual a cero.')
                data = dict(data, individuo=individual, chirp_raw=raw, genotipo=genotype)
            self.limpiar()
            self.files = set()
            self.lines.clear()
            self.metadata = data
            self.job = dict(id=secrets.token_hex(12), muestra=data.get('id'),
                            tipo='analisis' if analizar else 'base',
                            estado='procesando' if recalcular else 'subiendo', registrada=False,
                            progreso=0.0 if recalcular else None,
                            etapa=('Analizando la base procesada.' if analizar else 'Iniciando recálculo...') if recalcular else None,
                            mensaje=('Analizando la base procesada.' if analizar else 'Recalculando la base.')
                            if recalcular else 'Transfiriendo los nueve archivos de entrada.')
            self.touched = time.monotonic()
            if recalcular:
                self.ejecutar_async(False)
            else:
                work = self.root / '.work'
                work.mkdir(exist_ok=True)
                self.stage = Path(tempfile.mkdtemp(prefix='importacion-', dir=work))
            return self.job['id']

    def comprobar(self, job_id, status='subiendo'):
        if not self.job or self.job['id'] != job_id or self.job['estado'] != status:
            raise ValueError('Esta transferencia ya no está activa.')

    def subir(self, job_id, name, stream, length):
        with self.lock:
            self.comprobar(job_id)
            if name not in FILES:
                raise ValueError('Nombre de archivo no permitido.')
            limit = 2 * 1024**3 if name.endswith('.hdf5') else 32 * 1024**2
            if not 0 < length <= limit:
                raise ValueError('Tamaño no permitido: máximo 2 GiB por HDF5 y 32 MiB por CSV.')
            target = self.stage / name
            try:
                with target.open('wb') as output:
                    remaining = length
                    while remaining:
                        chunk = stream.read(min(remaining, 512 * 1024))
                        if not chunk:
                            raise ValueError('Transferencia incompleta. Selecciona la carpeta otra vez.')
                        output.write(chunk)
                        remaining -= len(chunk)
                self.files.add(name)
                self.touched = time.monotonic()
            except BaseException:
                target.unlink(missing_ok=True)
                self.files.discard(name)
                raise

    def procesar(self, job_id):
        with self.lock:
            self.comprobar(job_id)
            if self.files != FILES:
                raise ValueError('Faltan archivos: ' + ', '.join(sorted(FILES - self.files)))
            try:
                comprobar_duplicados(self.muestras(), self.metadata['id'], self.metadata['individuo'],
                                     {name: sha256(self.stage / name) for name in FILES if name.endswith('.hdf5')})
            except EntradaDuplicada as exc:
                self.job.update(estado='duplicado', mensaje=str(exc))
                self.limpiar()
                raise
            self.job.update(estado='procesando', progreso=0.0,
                            etapa='Validando e incorporando la muestra...',
                            mensaje='Validando e incorporando la muestra.')
            self.ejecutar_async(True)

    def cancelar(self, job_id):
        with self.lock:
            self.comprobar(job_id)
            self.job.update(estado='error', mensaje='Transferencia cancelada; puedes seleccionar la carpeta otra vez.')
            self.limpiar()

    def comprobar_cierre(self):
        with self.lock:
            if self.job and self.job['estado'] in ('subiendo', 'procesando'):
                raise ValueError('Espera a que termine el procesamiento o cancela la transferencia antes de cerrar.')
            self.cerrando = True

    def ejecutar_async(self, agregar):
        threading.Thread(target=self.ejecutar, args=(agregar,), name='neuro-importacion').start()

    def comando(self, *args):
        command = [sys.executable, '-u', str(self.root / 'laboratorio.py'), *args]
        with subprocess.Popen(command, cwd=self.root, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, text=True, encoding='utf-8', errors='replace') as process:
            for line in process.stdout:
                text = line.rstrip()
                if text.startswith('PROGRESO '):
                    parts = text.split(' ', 2)
                    if len(parts) >= 2:
                        try:
                            pct = float(parts[1])
                        except ValueError:
                            pct = None
                        if pct is not None:
                            with self.lock:
                                if self.job is not None:
                                    self.job['progreso'] = max(0.0, min(100.0, pct))
                                    self.job['etapa'] = (parts[2] if len(parts) > 2 else '')[:300]
                            continue
                with self.lock:
                    self.lines.append(text[:2000])
            if process.wait() != 0:
                raise ValueError('El procesamiento se detuvo. Revisa el detalle del error.')

    def ejecutar(self, agregar):
        status, message = 'completo', 'Base procesada y HTML actualizados. Ya puedes cargar los resultados.'
        try:
            if agregar:
                d = self.metadata
                args = ['agregar', '--id', d['id'], '--carpeta', str(self.stage),
                        '--genotipo=' + d['genotipo'], '--sexo', d['sexo'],
                        '--individuo', d['individuo'], '--chirp-raw', str(d['chirp_raw'])]
                if d.get('edad') is not None:
                    args += ['--edad', str(d['edad'])]
                self.comando(*args)
                with self.lock:
                    self.job.update(registrada=True, progreso=2.0,
                                    etapa='Muestra validada. Iniciando cálculo de redes...',
                                    mensaje='Muestra validada. Recalculando redes, tablas y HTML.')
            if self.job.get('tipo') == 'analisis':
                self.comando('analizar', '--forzar')
                message = 'Informe de grupos actualizado desde la base procesada.'
            else:
                self.comando('actualizar')
        except Exception as exc:
            with self.lock:
                status, message = 'error', str(exc)
                if self.job['registrada']:
                    message += ' La muestra quedó registrada; usa Recalcular base para reanudar.'
        finally:
            with self.lock:
                self.limpiar()
                extra = {'progreso': 100.0, 'etapa': 'Completado'} if status == 'completo' else {}
                self.job.update(estado=status, mensaje=message, **extra)


class Handler(SimpleHTTPRequestHandler):
    def __init__(self, *args, importer, **kwargs):
        self.importer = importer
        super().__init__(*args, directory=str(importer.root), **kwargs)

    def log_message(self, *_):
        pass

    def end_headers(self):
        self.send_header('Cache-Control', 'no-store')
        self.send_header('X-Content-Type-Options', 'nosniff')
        super().end_headers()

    def respuesta(self, data, status=200):
        raw = json.dumps(data, ensure_ascii=False, allow_nan=False).encode('utf-8')
        self.send_response(status)
        self.send_header('Content-Type', 'application/json; charset=utf-8')
        self.send_header('Content-Length', str(len(raw)))
        self.end_headers()
        self.wfile.write(raw)

    def permitido(self, mutate=False):
        origin = f'http://127.0.0.1:{self.server.server_port}'
        if self.headers.get('Host') != origin.removeprefix('http://'):
            self.respuesta(dict(error='Host local inválido.'), 403)
            return False
        if self.headers.get('Origin', origin) != origin:
            self.respuesta(dict(error='Origen no permitido.'), 403)
            return False
        if mutate and not secrets.compare_digest(self.headers.get('X-Neuro-Token', ''), self.importer.token):
            self.respuesta(dict(error='Recarga la página para conectar con el servidor local.'), 403)
            return False
        return True

    def do_GET(self):
        if not self.permitido():
            return
        path = urlsplit(self.path).path
        if path == '/api/estado':
            self.respuesta(self.importer.estado())
            return
        if path == '/api/analisis':
            from estado_analisis import publico
            self.respuesta(publico(self.importer.root))
            return
        if path == '/':
            self.path = '/index.html'
            path = self.path
        target = Path(self.translate_path(path)).resolve()
        root = self.importer.root.resolve()
        allowed = target == root / 'index.html' or any(
            target.is_relative_to(root / folder) for folder in ('informe_actual', 'informe_set2', 'docs'))
        if not allowed or not target.is_relative_to(root) or target.is_dir():
            self.send_error(404)
            return
        super().do_GET()

    def do_HEAD(self):
        # No publicar directorios, inventarios ni entradas mediante HEAD.
        self.send_error(405)

    def mutar(self):
        if not self.permitido(mutate=True):
            self.close_connection = True
            return
        try:
            request = urlsplit(self.path)
            query = parse_qs(request.query)
            job_id = query.get('tarea', [''])[0]
            length = int(self.headers.get('Content-Length', '0'))
            if self.command == 'PUT' and request.path == '/api/archivo':
                self.connection.settimeout(60)
                self.importer.subir(job_id, query.get('nombre', [''])[0], self.rfile, length)
            elif self.command == 'POST':
                if not 0 <= length <= 8192:
                    raise ValueError('Solicitud demasiado grande.')
                data = json.loads(self.rfile.read(length) or '{}')
                if not isinstance(data, dict):
                    raise ValueError('La solicitud debe ser un objeto JSON.')
                if request.path in ('/api/importar', '/api/recalcular', '/api/analizar'):
                    self.importer.iniciar(data, recalcular=request.path.endswith('recalcular'),
                                          analizar=request.path.endswith('analizar'))
                elif request.path == '/api/procesar':
                    self.importer.procesar(job_id)
                elif request.path == '/api/cerrar':
                    self.importer.comprobar_cierre()
                    self.respuesta(dict(cerrado=True))
                    self.wfile.flush()
                    threading.Thread(target=self.server.shutdown, name='neuro-cierre').start()
                    return
                else:
                    self.send_error(404)
                    return
            elif self.command == 'DELETE' and request.path == '/api/importar':
                self.importer.cancelar(job_id)
            else:
                self.send_error(404)
                return
            self.respuesta(self.importer.estado())
        except EntradaDuplicada as exc:
            self.close_connection = True
            self.respuesta(exc.respuesta(), 409)
        except (ValueError, KeyError, TypeError, OSError) as exc:
            self.close_connection = True
            self.respuesta(dict(error=str(exc)), 400)

    do_POST = do_PUT = do_DELETE = mutar


def crear_servidor(port=8765, root=ROOT):
    importer = Importador(root)
    server = ThreadingHTTPServer(('127.0.0.1', port), partial(Handler, importer=importer))
    server.importer = importer
    return server


def servir(port=8765, abrir=True):
    from almacenamiento import guardar_json
    with bloqueo_servidor(), crear_servidor(port) as server:
        url = f'http://127.0.0.1:{server.server_port}/'
        record = ROOT / '.work/servidor.json'
        guardar_json(record, dict(url=url, proyecto_id=proyecto_id(ROOT), pid=os.getpid()))
        try:
            print(f'Laboratorio local: {url}\nSelecciona «Importar datos» en el HTML. Ctrl+C para cerrar.', flush=True)
            if abrir:
                webbrowser.open(url)
            server.serve_forever()
        except KeyboardInterrupt:
            print('\nServidor cerrado. Los cálculos iniciados terminarán antes de salir.', flush=True)
        finally:
            record.unlink(missing_ok=True)
            with server.importer.lock:
                if server.importer.job and server.importer.job['estado'] == 'subiendo':
                    server.importer.limpiar()
