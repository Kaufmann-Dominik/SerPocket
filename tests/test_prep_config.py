import pytest
import yaml

from protease_pockets.config import ConfigError, Settings
from protease_pockets.prep.config import Overrides, load_het_groups, load_prep_config


def test_default_config_valid_and_opls4(settings):
    cfg, files = load_prep_config(settings, "MASP2")
    assert cfg.force_field == "S-OPLS"            # D9: OPLS4, never the CLI default OPLS_2005
    assert cfg.reference_ph == 7.4
    assert cfg.waters.policy == "keep_all"
    assert cfg.overrides.applied() == {}
    assert files[0].name == "default.yaml"


def test_confirmed_tolerances(settings):
    v = load_prep_config(settings)[0].validation
    assert v.versus_original.protein_heavy_atom_rmsd_max == 0.5
    assert v.versus_original.binding_site_heavy_atom_rmsd_max == 0.4
    assert v.versus_original.ligand_heavy_atom_rmsd_max == 0.5


def test_no_target_data_in_default_yaml(settings):
    text = (settings.config_dir / "preparation" / "default.yaml").read_text().lower()
    for forbidden in ("masp", "o00187", "a1a1z", "9d40", "483", "627"):
        assert forbidden not in text


def test_het_groups(settings):
    het = load_het_groups(settings)
    assert het.classify("GOL") == "adjuvant"
    assert het.classify("ca") == "cofactor"
    assert het.classify("HOH") == "water"
    assert het.classify("A1A1Z") == "unknown"


def test_overrides_need_justification():
    with pytest.raises(ValueError):
        Overrides(keep_hets=["CA"])
    assert Overrides(keep_hets=["CA"], justification="structural calcium").applied() == {"keep_hets": ["CA"]}


def _settings_with(tmp_path, default_extra=None, target=None):
    src = Settings().config_dir / "preparation"
    dst = tmp_path / "preparation"
    (dst / "targets").mkdir(parents=True)
    d = yaml.safe_load((src / "default.yaml").read_text())
    d.update(default_extra or {})
    (dst / "default.yaml").write_text(yaml.safe_dump(d))
    if target is not None:
        (dst / "targets" / "T1.yaml").write_text(yaml.safe_dump(target))
    return Settings(tmp_path)


def test_target_file_only_overrides(tmp_path):
    s = _settings_with(tmp_path, target={"reference_ph": 6.0})
    with pytest.raises(ConfigError):
        load_prep_config(s, "T1")


def test_target_override_merged_and_logged(tmp_path):
    s = _settings_with(tmp_path, target={"overrides": {"cap_termini": False, "justification": "x"}})
    cfg, files = load_prep_config(s, "T1")
    assert cfg.overrides.applied() == {"cap_termini": False}
    assert len(files) == 2


def test_default_must_not_hold_overrides(tmp_path):
    s = _settings_with(tmp_path, default_extra={"overrides": {"ligand": "X", "justification": "y"}})
    with pytest.raises(ConfigError):
        load_prep_config(s)


def test_glycans_are_their_own_class_and_removed_by_default(settings):
    het = load_het_groups(settings)
    for sugar in ("NAG", "BMA", "FUC"):
        assert het.classify(sugar) == "glycan"
    cfg, _ = load_prep_config(settings)
    assert cfg.cleaning.remove_glycans is True


def test_chymotrypsin_override_is_justified(settings):
    cfg, files = load_prep_config(settings, "CHYMOTRYPSIN")
    assert cfg.overrides.applied() == {"remove_chains": ["A"]}
    assert "disulfide" in cfg.overrides.justification and files[-1].name == "CHYMOTRYPSIN.yaml"
    with pytest.raises(ValueError):
        Overrides(remove_chains=["A"])          # an override without justification is refused


def test_thrombin_override_removes_the_hirugen_chain(settings):
    cfg, _ = load_prep_config(settings, "THROMBIN")
    assert cfg.overrides.applied() == {"remove_chains": ["I"]}
    assert "hirudin" in cfg.overrides.justification
