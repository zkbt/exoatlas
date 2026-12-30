import copy
import pickle
import warnings

import numpy as np
import pytest

from exoatlas import (
    BadMass,
    Exoplanets,
    ExoplanetsPS,
    GoodMass,
    Kepler,
    Population,
    SolarSystem,
    SolarSystemDwarfPlanets,
    SolarSystemMinorPlanets,
    SolarSystemMoons,
    TransitingExoplanets,
    load_population,
)
from exoatlas.imports import QTable, ascii, u


def _make_offline_exoplanet_table():
    return QTable(
        {
            "name": ["Planet A b", "Planet B c"],
            "hostname": ["Star A", "Star B"],
            "radius": [1.5, 2.3] * u.Rearth,
            "mass": [3.0, 6.0] * u.Mearth,
            "mass_uncertainty_lower": [0.2, 2.5] * u.Mearth,
            "mass_uncertainty_upper": [0.2, 2.5] * u.Mearth,
            "detected_in_transit": [1, 1],
            "discovery_facility": ["Kepler", "TESS"],
            "mass_reference": ["Ref 2024", "Ref 2025"],
        }
    )


def _instantiate_without_download(cls, table, label=None, **plotkw):
    obj = cls.__new__(cls)
    Population.__init__(obj, standard=table, label=label or cls.label, **plotkw)
    return obj


def test_ecsv_roundtrip_preserves_solarsystem_subclass_and_plotkw(tmp_path):
    earth = SolarSystem()["Earth"]
    earth.table.meta["custom_note"] = "keep-me"

    path = tmp_path / "earth.ecsv"
    earth.save(path)

    loaded = Population(path)
    assert type(loaded) is SolarSystem
    assert loaded.label == earth.label
    assert loaded._plotkw == {
        k: (v.item() if isinstance(v, np.generic) else v)
        for k, v in earth._plotkw.items()
    }
    assert loaded.color == "orangered"
    assert loaded.s == 256
    assert loaded.annotate_planets is True
    assert loaded.table.meta.get("custom_note") == "keep-me"
    assert "population_class" not in loaded.table.meta
    assert "plotkw" not in loaded.table.meta
    assert "label" not in loaded.table.meta
    assert np.allclose(
        loaded.radius().to_value(u.Rearth), earth.radius().to_value(u.Rearth)
    )
    assert len(loaded["Earth"]) == 1

    loaded_via_func = load_population(str(path), label="Custom Earth", color="teal")
    assert type(loaded_via_func) is SolarSystem
    assert loaded_via_func.label == "Custom Earth"
    assert loaded_via_func.color == "teal"


def test_ecsv_roundtrip_preserves_other_solarsystem_subclasses(tmp_path):
    for cls in (SolarSystemDwarfPlanets, SolarSystemMoons):
        pop = cls()[:2]
        path = tmp_path / f"{cls.__name__}.ecsv"
        pop.save(path)

        reloaded = Population(path)
        assert type(reloaded) is cls
        assert len(reloaded) == len(pop)
        assert list(reloaded.name()) == list(pop.name())


def test_ecsv_roundtrip_preserves_exoplanet_subclasses_and_attrs(tmp_path):
    table = _make_offline_exoplanet_table()

    # Exoplanets + ExoplanetsPS (with reference index restored)
    exo = _instantiate_without_download(Exoplanets, table, label="My Exoplanets")
    exo_path = tmp_path / "exo.txt"
    exo.save(exo_path)
    exo_loaded = Population(exo_path)
    assert type(exo_loaded) is Exoplanets
    assert exo_loaded.label == "My Exoplanets"
    assert hasattr(exo_loaded, "update_reference")

    ps = _instantiate_without_download(ExoplanetsPS, table, label="PS")
    ps._add_references_as_indices()
    ps_path = tmp_path / "ps.ecsv"
    ps.save(ps_path)
    ps_loaded = Population.load(ps_path)
    assert type(ps_loaded) is ExoplanetsPS
    assert "mass_reference" in ps_loaded._list_table_indices()

    # TransitingExoplanets and Kepler
    transiting = _instantiate_without_download(
        TransitingExoplanets, table, label="Transiting"
    )
    trans_path = tmp_path / "transiting.ecsv"
    transiting.save(trans_path)
    assert type(Population(trans_path)) is TransitingExoplanets

    kepler = _instantiate_without_download(Kepler, table[:1], label="Kepler")
    kepler_path = tmp_path / "kepler.ecsv"
    kepler.save(kepler_path)
    kepler_loaded = Exoplanets.load(kepler_path)
    assert type(kepler_loaded) is Kepler
    assert bool(kepler_loaded.to_include()[0]) is True

    # GoodMass / BadMass persist maximum_uncertainty
    for cls, sigma in ((GoodMass, 5), (BadMass, 4)):
        pop = _instantiate_without_download(cls, table, label=cls.__name__)
        pop.maximum_uncertainty = 1 / sigma
        path = tmp_path / f"{cls.__name__}.ecsv"
        pop.save(path)
        reloaded = Population.load(path)
        assert type(reloaded) is cls
        assert reloaded.maximum_uncertainty == pytest.approx(1 / sigma)
        assert len(reloaded.to_include()) == len(table)

    # SolarSystemMinorPlanets persists minimum_diameter & recreates downloader
    minor = _instantiate_without_download(SolarSystemMinorPlanets, table, label="Minor")
    minor.minimum_diameter = 25 * u.km
    minor_path = tmp_path / "minor.ecsv"
    minor.save(minor_path)
    minor_loaded = Population(minor_path)
    assert type(minor_loaded) is SolarSystemMinorPlanets
    assert minor_loaded.minimum_diameter == 25 * u.km
    assert minor_loaded._downloader.minimum_diameter == 25 * u.km


def test_ecsv_roundtrip_preserves_custom_subclass(tmp_path):
    class CustomPopulation(Population):
        def greeting(self):
            return f"hello {self.label}"

    fake = QTable({"name": ["a", "b"], "hostname": ["s1", "s2"]})
    pop = CustomPopulation(standard=fake, label="custom")
    path = tmp_path / "custom.ecsv"
    pop.save(path)

    loaded = Population(path)
    assert type(loaded) is CustomPopulation
    assert loaded.greeting() == "hello custom"


def test_ecsv_legacy_and_safety_fallbacks(tmp_path):
    # Legacy ECSV saved without population_class metadata
    t = QTable({"name": ["Earth"], "hostname": ["Sun"]})
    t.meta["label"] = "Legacy"
    t.meta["plotkw"] = {"color": "navy"}
    legacy_path = tmp_path / "legacy.ecsv"
    t.write(legacy_path, format="ascii.ecsv", overwrite=True)

    loaded_base = Population(legacy_path)
    assert type(loaded_base) is Population
    assert loaded_base.label == "Legacy"
    assert loaded_base.color == "navy"

    loaded_as_solar = SolarSystem.load(legacy_path)
    assert type(loaded_as_solar) is SolarSystem
    assert loaded_as_solar.color == "navy"

    # Untrusted / non-Population class metadata must NEVER execute or return non-Population
    malicious_path = tmp_path / "malicious.ecsv"
    t_bad = QTable({"name": ["Earth"], "hostname": ["Sun"]})
    t_bad.meta["label"] = "Untrusted"
    t_bad.meta["plotkw"] = {}
    t_bad.meta["population_class"] = {"module": "os", "qualname": "system"}
    t_bad.write(malicious_path, format="ascii.ecsv", overwrite=True)

    with pytest.warns(UserWarning, match="Could not resolve saved population class"):
        safe_loaded = Population(malicious_path)
    assert type(safe_loaded) is Population

    # Incompatible subclass load raises TypeError
    solar_path = tmp_path / "solar.ecsv"
    SolarSystem()["Earth"].save(solar_path)
    with pytest.raises(TypeError, match="not a subclass of Exoplanets"):
        Exoplanets.load(solar_path)


def test_pickle_and_deepcopy_preserve_full_object_state(tmp_path):
    table = _make_offline_exoplanet_table()
    exo = _instantiate_without_download(Exoplanets, table, label="Curated")
    refs = _instantiate_without_download(
        ExoplanetsPS, table, label="Individual References"
    )
    refs._add_references_as_indices()
    exo.individual_references = refs
    exo.custom_tag = {"version": 2}

    # Direct pickle & deepcopy
    unpickled = pickle.loads(pickle.dumps(exo))
    assert type(unpickled) is Exoplanets
    assert type(unpickled.individual_references) is ExoplanetsPS
    assert unpickled.custom_tag == {"version": 2}
    assert "mass_reference" in unpickled.individual_references._list_table_indices()
    assert np.allclose(
        unpickled.radius().to_value(u.Rearth), exo.radius().to_value(u.Rearth)
    )
    assert len(unpickled["Planet A b"]) == 1

    copied = copy.deepcopy(exo)
    assert type(copied) is Exoplanets
    assert copied.custom_tag == {"version": 2}

    # ECSV warns when individual_references is attached; pickle saves cleanly without warning
    ecsv_path = tmp_path / "exo_with_refs.ecsv"
    with pytest.warns(UserWarning, match="individual_references"):
        exo.save(ecsv_path)

    pkl_path = tmp_path / "exo_with_refs.pkl"
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        exo.save(pkl_path)
    assert not caught

    loaded_pkl = Population(pkl_path)
    assert type(loaded_pkl) is Exoplanets
    assert type(loaded_pkl.individual_references) is ExoplanetsPS
    assert loaded_pkl.custom_tag == {"version": 2}
    assert len(loaded_pkl["Planet A b"].individual_references) == 1

    # Explicit format='pickle' with non-.pkl extension and overwrite=False guard
    custom_ext = tmp_path / "exo.dat"
    exo.save(custom_ext, format="pickle")
    assert type(Population.load(custom_ext, format="pickle")) is Exoplanets
    with pytest.raises(FileExistsError):
        exo.save(custom_ext, format="pickle", overwrite=False)

    # Type guards on pickle load and invalid format
    not_a_pop = tmp_path / "dict.pkl"
    with open(not_a_pop, "wb") as handle:
        pickle.dump({"not": "a population"}, handle)
    with pytest.raises(TypeError, match="not an instance of Population"):
        Population.load(not_a_pop)

    with pytest.raises(TypeError, match="not an instance of SolarSystem"):
        SolarSystem.load(pkl_path)

    with pytest.raises(ValueError, match="Unsupported population file format"):
        exo.save(tmp_path / "bad.xyz", format="hdf99")


def test_default_filename_for_ecsv_and_pickle(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    earth = SolarSystem()["Earth"]

    earth.save()
    ecsv_default = tmp_path / f"exoatlas-population-{earth._fileprefix}.ecsv"
    assert ecsv_default.exists()
    assert type(Population(ecsv_default)) is SolarSystem

    earth.save(format="pickle")
    pkl_default = tmp_path / f"exoatlas-population-{earth._fileprefix}.pkl"
    assert pkl_default.exists()
    assert type(Population(pkl_default)) is SolarSystem

    with pytest.warns(UserWarning, match="will not be overwritten"):
        with pytest.raises(FileExistsError):
            earth.save(format="pickle")


def test_ecsv_ignores_unexpected_and_malformed_metadata(tmp_path):
    earth = SolarSystem()["Earth"]
    original_table_len = len(earth.table)

    # Unexpected / malicious population_attributes keys must warn and be ignored.
    injected_path = tmp_path / "injected_attrs.ecsv"
    earth.save(injected_path)
    table = QTable(ascii.read(injected_path))
    table.meta["population_attributes"] = {
        "table": "INJECTED_STRING",
        "unexpected_attr": 1337,
    }
    table.write(injected_path, format="ascii.ecsv", overwrite=True)

    with pytest.warns(UserWarning, match="Ignoring unexpected population attribute"):
        loaded = Population(injected_path)
    assert type(loaded) is SolarSystem
    assert isinstance(loaded.table, QTable)
    assert len(loaded.table) == original_table_len
    assert not hasattr(loaded, "unexpected_attr")

    # Non-dict population_attributes and plotkw metadata must warn and not crash.
    malformed_path = tmp_path / "malformed_meta.ecsv"
    earth.save(malformed_path)
    table = QTable(ascii.read(malformed_path))
    table.meta["population_attributes"] = "not-a-dict"
    table.meta["plotkw"] = "not-a-dict"
    table.write(malformed_path, format="ascii.ecsv", overwrite=True)

    with pytest.warns(UserWarning, match="Ignoring malformed"):
        loaded_malformed = Population(malformed_path)
    assert type(loaded_malformed) is SolarSystem
    assert len(loaded_malformed.table) == original_table_len
