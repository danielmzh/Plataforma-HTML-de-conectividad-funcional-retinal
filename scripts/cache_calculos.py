"""Caché por tarea; añadir vistas o cambiar el HTML no invalida correlaciones."""
from pathlib import Path
import hashlib
import json

# Aumentar la revisión del método si cambia su prueba, bins o estimador.
REVISIONS = {'cross': 1, 'cumulative_residual': 1, 'window_residual': 1,
             'repetition_residual': 1, 'chirp_phase_cumulative': 1,
             'chirp_phase_residual': 1, 'chirp_phase_repetition': 1,
             'chirp_phase_full_shuffle': 1, 'chirp_phase_full_shuffle_batch': 1,
             'phase_cross_exact': 1, 'local_residual': 1, 'prefix_conditional_residual': 1}


def identity(*values):
    digest = hashlib.sha256()
    for value in values:
        raw = value if isinstance(value, bytes) else json.dumps(value, sort_keys=True,
                    ensure_ascii=False, separators=(',', ':'), allow_nan=False).encode()
        digest.update(len(raw).to_bytes(8, 'big')); digest.update(raw)
    return digest.hexdigest()


class CacheCalculos:
    def __init__(self, root, context):
        self.root = Path(root)
        self.context = context
        self.hits = 0
        self.misses = 0

    def path(self, method, task):
        return self.root/method/(identity(self.context, REVISIONS[method], task)+'.json')

    def get(self, method, task):
        try:
            result = json.loads(self.path(method, task).read_text())
        except (FileNotFoundError, ValueError):
            self.misses += 1
            return None
        self.hits += 1
        return result

    def put(self, method, task, result):
        dest = self.path(method, task)
        dest.parent.mkdir(parents=True, exist_ok=True)
        temporary = dest.with_suffix('.tmp')
        temporary.write_text(json.dumps(result, ensure_ascii=False, allow_nan=False,
                                        separators=(',', ':')))
        temporary.replace(dest)
        return result

    def get_arrays(self, method, task):
        import numpy as np
        try:
            with np.load(self.path(method, task).with_suffix('.npz'), allow_pickle=False) as saved:
                result = {key: saved[key] for key in saved.files}
        except (FileNotFoundError, ValueError, OSError):
            self.misses += 1
            return None
        self.hits += 1
        return result

    def put_arrays(self, method, task, result):
        import numpy as np
        dest = self.path(method, task).with_suffix('.npz')
        dest.parent.mkdir(parents=True, exist_ok=True)
        temporary = dest.with_suffix('.tmp')
        with temporary.open('wb') as stream:
            np.savez_compressed(stream, **result)
        temporary.replace(dest)
        return result
