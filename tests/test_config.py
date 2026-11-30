import importlib

from hippo_memory_spatial import config


def test_data_dir_from_env(monkeypatch, tmp_path):
    monkeypatch.setenv("HIPPO_DATA_DIR", str(tmp_path))
    importlib.reload(config)
    assert config.DATA_DIR == tmp_path
