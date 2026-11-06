"""Package-relative input paths and explicit safe output handling."""
from pathlib import Path
import hashlib
import json

PACKAGE_ROOT = Path(__file__).resolve().parent.parent
DATA_ROOT = PACKAGE_ROOT / 'data'

def require(condition, message):
    if not condition:
        raise ValueError(message)

def data_path(name):
    path = (DATA_ROOT / name).resolve()
    require(path.is_relative_to(DATA_ROOT), 'input path escapes the data directory')
    return path

def read_json(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))

def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def prepare_output(path):
    """Create a new output directory without touching frozen package contents."""
    path=Path(path).expanduser().resolve()
    if path.is_relative_to(PACKAGE_ROOT):
        relative=path.relative_to(PACKAGE_ROOT)
        if not relative.parts or relative.parts[0] not in ('outputs', 'reruns'):
            raise ValueError('output must be outside the frozen package or under outputs/ or reruns/')
    if path.exists():
        raise FileExistsError('refusing to overwrite an existing output: '+str(path))
    path.mkdir(parents=True,exist_ok=False)
    return path

def require_empty_output(path):
    """Validate a directory already created by the public CLI."""
    path=Path(path).resolve()
    require(path.is_dir(), 'output directory must already exist')
    if path.is_relative_to(PACKAGE_ROOT):
        rel=path.relative_to(PACKAGE_ROOT)
        require(bool(rel.parts) and rel.parts[0] in ('outputs','reruns'), 'output cannot be inside frozen package files')
    require(not any(path.iterdir()), 'output directory must be empty')
    return path
