"""Import a numbered pipeline script, whose file name is not a valid module name."""
import importlib.util
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parents[1]


def load(filename):
    spec = importlib.util.spec_from_file_location(Path(filename).stem, SCRIPTS / filename)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module
