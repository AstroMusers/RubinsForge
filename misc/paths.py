"""Repository-local paths for RubinsForge inputs and generated files."""

import os
from pathlib import Path

PATH_ENV_VAR = "RUBINSFORGE_PATH"
DEFAULT_REPOSITORY_PATH = Path(__file__).resolve().parents[1]


def get_repository_path():
    path = os.environ.get(PATH_ENV_VAR)

    if not path or not path.strip():
        return DEFAULT_REPOSITORY_PATH

    return Path(path).expanduser().resolve()


def get_data_path():
    return get_repository_path() / "data"


def get_visuals_path():
    return get_repository_path() / "visuals"