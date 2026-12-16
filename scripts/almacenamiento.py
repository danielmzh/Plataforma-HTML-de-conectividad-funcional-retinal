"""Escritura atómica: un resultado actual y manifiestos separados de la caché."""
import hashlib
import json
from pathlib import Path


def guardar_json(path, data, pretty=False):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix+'.tmp')
    temporary.write_text(json.dumps(data, ensure_ascii=False, allow_nan=False,
                         indent=2 if pretty else None,
                         separators=None if pretty else (',', ':'))+'\n')
    temporary.replace(path)


def sha256(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()
