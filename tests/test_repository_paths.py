from pathlib import Path

import pytest

from misc.paths import (
    get_data_path,
    get_repository_path,
    get_visuals_path,
)


def test_repository_paths_use_configured_root(monkeypatch, tmp_path):
    monkeypatch.setenv("RUBINSFORGE_PATH", str(tmp_path))

    assert get_repository_path() == tmp_path
    assert get_data_path() == tmp_path / "data"
    assert get_visuals_path() == tmp_path / "visuals"


def test_repository_path_defaults_to_checkout(monkeypatch):
    monkeypatch.delenv("RUBINSFORGE_PATH", raising=False)

    root = Path(__file__).resolve().parents[1]

    assert get_repository_path() == root
    assert get_data_path() == root / "data"
    assert get_visuals_path() == root / "visuals"


@pytest.mark.parametrize("value", ["", " ", "   "])
def test_empty_environment_variable_defaults_to_checkout(
    monkeypatch, value
):
    monkeypatch.setenv("RUBINSFORGE_PATH", value)

    assert get_repository_path() == Path(__file__).resolve().parents[1]


def test_repository_path_resolves_relative_paths(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("RUBINSFORGE_PATH", "simulation_data")

    assert get_repository_path() == tmp_path / "simulation_data"


def test_repository_path_expands_home_directory(monkeypatch):
    monkeypatch.setenv("RUBINSFORGE_PATH", "~/RubinsForge")

    assert get_repository_path() == (
        Path.home() / "RubinsForge"
    ).resolve()


def test_repository_path_reflects_environment_changes(
    monkeypatch, tmp_path
):
    first = tmp_path / "first"
    second = tmp_path / "second"

    monkeypatch.setenv("RUBINSFORGE_PATH", str(first))
    assert get_repository_path() == first

    monkeypatch.setenv("RUBINSFORGE_PATH", str(second))
    assert get_repository_path() == second