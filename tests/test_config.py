import pytest
import yaml

from protease_pockets.config import ConfigError, Settings, TargetsConfig


def test_ten_targets_with_reference(settings):
    cfg = settings.targets
    assert len(cfg.targets) == 10
    assert cfg.reference_target == "MASP2"
    assert [t.id for t in cfg.targets] == [
        "MASP2", "MASP1", "C1S", "FXA", "THROMBIN", "CHYMOTRYPSIN", "FXIA", "FXIIA", "CFB", "CFD"]


def test_each_target_has_one_primary_entity(settings):
    for t in settings.targets.targets:
        assert sum(e.role == "primary" for e in t.entities) == 1


def test_chymotrypsin_entity_decision_pending(settings):
    chymo = settings.targets.get("CHYMOTRYPSIN")
    assert chymo.entity_decision == "pending_review"
    assert {"P00766", "Q99895"} <= set(chymo.accessions)
    assert any(e.species_exception for e in chymo.entities)


def test_unknown_target_raises(settings):
    with pytest.raises(ConfigError):
        settings.targets.get("TRYPSIN")


def test_rejects_unknown_keys():
    data = {"reference_target": "X", "targets": [{"id": "X", "name": "x", "active_form": "a", "typo": 1,
                                                    "entities": [{"accession": "P1", "isoform": "P1-1",
                                                                  "species": "Homo sapiens"}]}]}
    with pytest.raises(ValueError):
        TargetsConfig.model_validate(data)


def test_missing_config_file(tmp_path):
    with pytest.raises(ConfigError):
        Settings(tmp_path).targets


def test_environment_config(settings):
    env = settings.environment
    assert env.schrodinger.required_env.get("GLIBC_TUNABLES") == "glibc.rtld.execstack=2"
    assert "prepwizard" in env.schrodinger.utilities
