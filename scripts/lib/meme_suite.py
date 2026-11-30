"""Locate a MEME suite program and the environment its relocated installation needs."""
import os
import shutil
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parents[1]


def meme_program(name):
    """Return the resolved executable and an environment for running it.

    A relocated MEME installation keeps the original Perl shebang in its libexec
    scripts, so MEME_LIBEXEC_DIR points at the wrappers in scripts/, which call
    them with the environment's Perl.
    """
    executable = Path(shutil.which(name) or name).resolve()
    prefix = executable.parent.parent
    data_dir = next((path for path in sorted((prefix / "share").glob("meme-*"))
                     if (path / "template.eps").is_file()), None)
    if data_dir is None:
        raise FileNotFoundError(f"MEME data directory (template.eps) not found below {prefix / 'share'}")
    environment = dict(os.environ, MEME_PREFIX=str(prefix), MEME_BIN_DIR=str(prefix / "bin"),
                       MEME_DATA_DIR=str(data_dir), MEME_LIBEXEC_DIR=str(SCRIPTS))
    return executable, environment
