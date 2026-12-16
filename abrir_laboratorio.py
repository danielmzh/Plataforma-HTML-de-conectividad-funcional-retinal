#!/usr/bin/env python3
"""Abre la página y mantiene el cálculo Python en segundo plano."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
import webbrowser

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / 'scripts'))
from servidor import servidor_activo


def elegir_python(root):
    candidates = [root / '.venv/bin/python', root / '.venv/Scripts/python.exe',
                  Path(sys.executable)]
    if shutil.which('python3'):
        candidates.append(Path(shutil.which('python3')))
    for candidate in dict.fromkeys(candidates):
        if not candidate.is_file():
            continue
        try:
            result = subprocess.run([str(candidate), '-c',
                                     'import sys, numpy, scipy, h5py; assert sys.version_info >= (3, 11)'],
                                    stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=20)
            if result.returncode == 0:
                return str(candidate)
        except (OSError, subprocess.TimeoutExpired):
            continue
    raise RuntimeError('Falta el entorno de cálculo (Python con NumPy, SciPy y h5py). '
                       'Instala una vez las dependencias indicadas en README.md; '
                       'después podrás abrir e importar sin usar la terminal.')


def iniciar(root=ROOT, abrir=True, timeout=30):
    root = Path(root).resolve()
    url = servidor_activo(root)
    if not url:
        python = elegir_python(root)
        work = root / '.work'
        work.mkdir(exist_ok=True)
        log = work / 'servidor.log'
        options = dict(start_new_session=True) if os.name != 'nt' else dict(
            creationflags=subprocess.CREATE_NO_WINDOW)
        with log.open('ab') as output:
            process = subprocess.Popen([python, str(root / 'laboratorio.py'), 'servir',
                                        '--puerto', '0', '--sin-abrir'], cwd=root,
                                       stdin=subprocess.DEVNULL, stdout=output, stderr=output, **options)
        deadline = time.monotonic() + timeout
        exited = None
        while time.monotonic() < deadline:
            url = servidor_activo(root)
            if url:
                break
            if process.poll() is not None:
                # Otro doble clic puede haber ganado el bloqueo y estar terminando de iniciar.
                exited = exited or time.monotonic()
                if time.monotonic() - exited > 1.5:
                    raise RuntimeError('No se pudo abrir el laboratorio. Detalle:\n' +
                                       log.read_text(encoding='utf-8', errors='replace')[-3000:])
            time.sleep(.15)
        if not url:
            raise RuntimeError('El laboratorio tardó demasiado en iniciar. '
                               'Revisa .work/servidor.log y vuelve a abrir el acceso.')
    if abrir and not webbrowser.open(url + '#importar'):
        raise RuntimeError(f'El laboratorio está listo, pero no se pudo abrir el navegador. Abre {url}')
    return url


def mostrar_error(message):
    try:
        import tkinter as tk
        from tkinter import messagebox
        window = tk.Tk()
        window.withdraw()
        messagebox.showerror('Abrir laboratorio', message, parent=window)
        window.destroy()
    except Exception:
        if shutil.which('zenity'):
            subprocess.run(['zenity', '--error', '--title=Abrir laboratorio', '--text=' + message])
        else:
            print(message, file=sys.stderr)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sin-abrir', action='store_true')
    args = parser.parse_args()
    try:
        iniciar(abrir=not args.sin_abrir)
    except (RuntimeError, OSError, ValueError) as exc:
        mostrar_error(str(exc))
        sys.exit(1)
