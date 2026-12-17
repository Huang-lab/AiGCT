"""The packaged aigct.yaml.sample must parse and carry what init_app and
install_db read from it.

PyPI 1.0.2 shipped a sample with a stray line at the top that made it invalid
YAML, so init_app failed on every fresh install (issue #6). These tests read
the sample the same way init_app does, through the installed package, and need
no benchmark database.
"""
import context  # noqa: F401
import yaml
from aigct.install_util import get_sample_config, init_config_file


def test_the_sample_parses_to_a_mapping():
    assert isinstance(get_sample_config(), dict)


def test_the_sample_has_every_key_init_app_and_install_db_use():
    config = get_sample_config()
    for key in ("log", "repository", "db", "plot"):
        assert isinstance(config.get(key), dict), key
    assert "dir" in config["log"]
    assert "output_dir" in config
    for key in ("root_dir", "source_url", "version"):
        assert config["repository"].get(key), key
    assert config["db"].get("url")


def test_the_source_url_points_at_a_zenodo_record():
    url = get_sample_config()["repository"]["source_url"]
    assert url.startswith("https://zenodo.org/records/")
    assert "aigct_repo.tar.gz" in url


def test_init_config_file_writes_a_config_that_reads_back(tmp_path):
    init_config_file(config_dir=str(tmp_path), data_dir="DATA",
                     output_dir="OUT", log_dir="LOG")
    with open(tmp_path / "aigct.yaml") as f:
        config = yaml.safe_load(f)
    assert config["repository"]["root_dir"] == "DATA"
    assert config["output_dir"] == "OUT"
    assert config["log"]["dir"] == "LOG"
    assert config["repository"]["source_url"] == \
        get_sample_config()["repository"]["source_url"]
