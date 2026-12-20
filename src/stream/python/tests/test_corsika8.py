"""obdeect stream from-corsika8: CORSIKA 8 Cherenkov Parquet output to a photon stream.

The C7 side is a CORSIKA IACT EventIO file with 1205 (plane) photon blocks, written here with the
layouts of cpp/include/obdeect/stream/eventio.hpp and corsika.hpp. The C8 side is the
cherenkov directory of the C8 Cherenkov module (light.parquet with the corsika8.config footer
metadata, array_offsets.parquet). Both carry the same truth, with dyadic values that are exact in
float32 and in the unit conversions (cm <-> m, ns, nm), so that the two streams must be identical.
"""

import json
import struct
import sys

import numpy as np
import obdeect.stream as obdeect_stream
import pytest
from obdeect.stream import cli, corsika8

pa = pytest.importorskip("pyarrow")
pc = pytest.importorskip("pyarrow.compute")
pq = pytest.importorskip("pyarrow.parquet")

EARTH_RADIUS_M = 6371000.0
OBSERVATION_LEVEL_M = 2200.0
TIME_OFFSET_NS = 2.5
ENERGY_GEV = 100.0
ZENITH_RAD = 0.25
AZIMUTH_RAD = 1.5
RUN_NUMBER = 7

# Telescope positions (array frame, m), heights above the observation level, radii.
TEL_X = [0.0, 50.0, -25.0]
TEL_Y = [0.0, -12.5, 25.0]
TEL_Z = [12.5, 12.5, 12.5]
TEL_R = [12.5, 12.5, 6.25]

# Keys that the two outputs do not share (documented in corsika8.py).
C7_ONLY = {"run": {"atmosphere_id", "spectral_index"}, "event": {"first_interaction_m"}}
C8_ONLY = {"run": {"cherenkov_wavelength_mode"}, "event": {"area_weight"}}


def _truth(n_shower, n_use, n_tel, wavelength_mode, seed=3):
    """Per shower: photon columns in obsId order (dyadic values), and the core offsets per use."""
    rng = np.random.default_rng(seed)
    showers = []
    for shower in range(n_shower):
        obs_ids, columns = (
            [],
            {
                k: []
                for k in (
                    "hitX",
                    "hitY",
                    "dirX",
                    "dirY",
                    "emissionAlt",
                    "wavelength",
                    "time",
                    "weight",
                )
            },
        )
        for obs in range(n_use * n_tel):
            count = 0 if (shower, obs) in {(1, 2)} else int(rng.integers(3, 30))
            if shower == 0 and obs == 0:
                count = 70000  # more than one chunk (2^16 rows)
            tel_obs = np.full(count, obs, dtype=np.uint32)
            obs_ids.append(tel_obs)
            columns["hitX"].append((rng.integers(-400, 401, count) / 4).astype(np.float32))
            columns["hitY"].append((rng.integers(-400, 401, count) / 4).astype(np.float32))
            columns["dirX"].append((rng.integers(-64, 65, count) / 128).astype(np.float32))
            columns["dirY"].append((rng.integers(-64, 65, count) / 128).astype(np.float32))
            columns["emissionAlt"].append(
                (2000.0 + rng.integers(0, 2000, count) / 2).astype(np.float32)
            )
            if wavelength_mode == "sampled":
                wl = 250.0 + rng.integers(0, 1400, count) / 4
            else:
                wl = np.zeros(count)
            columns["wavelength"].append(wl.astype(np.float32))
            columns["time"].append((rng.integers(0, 8000, count) / 8).astype(np.float32))
            columns["weight"].append((rng.integers(1, 17, count) / 4).astype(np.float32))
        hits = {k: np.concatenate(v) for k, v in columns.items()}
        hits["obsId"] = np.concatenate(obs_ids)
        hits["shower"] = np.full(hits["obsId"].size, shower, dtype=np.uint32)
        showers.append(hits)
    offsets = []
    for shower in range(n_shower):
        offsets.append([
            (float(4 - 3 * use - shower * 0.5), float(2 * use - 0.25 * shower), 3.0 + use)
            for use in range(n_use)
        ])
    return showers, offsets


def _write_c8(directory, n_shower, n_use, n_tel, wavelength_mode, run=None, drop=()):
    """Write a cherenkov directory as the C8 Cherenkov module does (plus test-only mutations)."""
    cherenkov = directory / "cherenkov"
    cherenkov.mkdir(parents=True)
    showers, offsets = _truth(n_shower, n_use, n_tel, wavelength_mode)
    light_schema = pa.schema([
        ("shower", pa.uint32()),
        ("obsId", pa.uint32()),
        *[
            (name, pa.float32())
            for name in (
                "hitX",
                "hitY",
                "dirX",
                "dirY",
                "emissionAlt",
                "wavelength",
                "time",
                "weight",
            )
        ],
    ])
    light = {k: np.concatenate([s[k] for s in showers]) for k in light_schema.names}
    # The offsets are those of CORSIKA 7 TELOFF: the displacement of the array.
    rows = [(s, u, x, y, a) for s, per in enumerate(offsets) for u, (x, y, a) in enumerate(per)]
    offsets_table = pa.table({
        "shower": pa.array([r[0] for r in rows], pa.uint32()),
        "useId": pa.array([r[1] for r in rows], pa.uint32()),
        "xOffset": pa.array([r[2] for r in rows], pa.float64()),
        "yOffset": pa.array([r[3] for r in rows], pa.float64()),
        "areaWeight": pa.array([r[4] for r in rows], pa.float64()),
    })
    pq.write_table(offsets_table, cherenkov / "array_offsets.parquet")
    observers = {}
    for use in range(n_use):
        for t in range(n_tel):
            name = "obs" if use * n_tel + t == 0 else f"obs{use * n_tel + t}"
            observers[name] = {
                "id": use * n_tel + t,
                "type": "SphericalObserver",
                "pointing": [0, 0, 1],
                "radius": TEL_R[t],
                "max_bunches": 0,
                "position": [TEL_X[t], TEL_Y[t], EARTH_RADIUS_M + OBSERVATION_LEVEL_M + TEL_Z[t]],
            }
    config = {
        "type": "Cherenkov",
        "bunching": 5.0,
        "time_offset": TIME_OFFSET_NS,
        "n_use": n_use,
        "n_tel": n_tel,
        "wavelength_min": 240.0,
        "wavelength_max": 1000.0,
        "wavelength_mode": wavelength_mode,
        "observers": observers,
    }
    if run is None:
        run = {
            "run_number": RUN_NUMBER,
            "observation_level_m": OBSERVATION_LEVEL_M,
            "earth_radius_m": EARTH_RADIUS_M,
            "primary_id": 1,
            "energy_gev": ENERGY_GEV,
            "zenith_rad": ZENITH_RAD,
            "azimuth_rad": AZIMUTH_RAD,
            "refraction_applied": 0,
        }
    if run is not False:
        config["run"] = run
    if "light" not in drop:
        table = pa.table(light, schema=light_schema)
        table = table.replace_schema_metadata({"corsika8.config": json.dumps(config)})
        pq.write_table(table, cherenkov / "light.parquet")
    return directory


def _set_config(directory, config):
    """Replace the corsika8.config metadata of light.parquet (test-only mutation)."""
    path = directory / "cherenkov" / "light.parquet"
    table = pq.read_table(path)
    table = table.replace_schema_metadata({"corsika8.config": json.dumps(config)})
    pq.write_table(table, path)


# --- C7 side: EventIO writer for the layouts of eventio.hpp -------------------------------------

SYNC = 0xD41F8A37


def _block(type_, version, ident, body):
    body = body + b"\0" * ((4 - len(body) % 4) % 4)
    return struct.pack("<IIII", SYNC, (type_ & 0xFFFF) | (version << 20), ident, len(body)) + body


def _float_block(type_, words):
    values = [0.0] * 273
    for index, value in words.items():
        values[index] = value
    return _block(type_, 0, 0, struct.pack("<i", len(values)) + struct.pack("<273f", *values))


def _write_c7(path, n_shower, n_use, n_tel, wavelength_mode):
    showers, offsets = _truth(n_shower, n_use, n_tel, wavelength_mode)
    out = [
        # RUNH: run number (word 2), observation level (word 6, cm), slope, energy range (GeV).
        _float_block(
            1200,
            {
                1: float(RUN_NUMBER),
                5: OBSERVATION_LEVEL_M * 100,
                15: 2.5,
                16: ENERGY_GEV,
                17: ENERGY_GEV,
            },
        ),
    ]
    telpos = struct.pack("<i", n_tel) + b"".join(
        struct.pack(f"<{n_tel}f", *[v * 100 for v in column[:n_tel]])
        for column in (TEL_X, TEL_Y, TEL_Z, TEL_R)
    )
    out.append(_block(1201, 0, 0, telpos))
    for shower in range(n_shower):
        hits = showers[shower]
        out.append(
            _float_block(
                1202,
                {
                    1: float(shower),  # event number (word 2)
                    2: 1.0,  # primary: gamma (word 3)
                    3: ENERGY_GEV,  # energy GeV (word 4)
                    6: 20000.0,  # first interaction, cm (word 7)
                    10: ZENITH_RAD,  # word 11
                    11: AZIMUTH_RAD,  # word 12
                    92: 0.0,  # array rotation (word 93)
                    95: 240.0,  # wavelength min nm (word 96)
                    96: 1000.0,  # wavelength max nm (word 97)
                },
            )
        )
        offs = offsets[shower]
        teloff = (
            struct.pack("<i", n_use)
            + struct.pack("<f", TIME_OFFSET_NS)
            + b"".join(struct.pack("<f", x * 100) for x, _, _ in offs)
            + b"".join(struct.pack("<f", y * 100) for _, y, _ in offs)
        )
        out.append(_block(1203, 0, 0, teloff))
        for use in range(n_use):
            for t in range(n_tel):
                obs = use * n_tel + t
                mask = hits["obsId"] == obs
                n = int(mask.sum())
                photons_sum = float(np.sum(hits["weight"][mask], dtype=np.float64))
                body = struct.pack("<hhfi", use, t, photons_sum, n)
                for i in np.flatnonzero(mask):
                    body += struct.pack(
                        "<8f",
                        hits["hitX"][i] * 100,
                        hits["hitY"][i] * 100,
                        hits["dirX"][i],
                        hits["dirY"][i],
                        hits["time"][i],
                        hits["emissionAlt"][i] * 100,
                        hits["weight"][i],
                        hits["wavelength"][i],
                    )
                out.append(_block(1205, 0, 1000 * use + t, body))
        out.append(_block(1209, 0, 0, struct.pack("<i", 1) + struct.pack("<f", 0.0)))
    out.append(_block(1210, 0, 0, struct.pack("<i", 1) + struct.pack("<f", 0.0)))
    path.write_bytes(b"".join(out))
    return path


def _records(path):
    return list(obdeect_stream.Reader(str(path)))


def _normalised(records, excluded):
    result = []
    for record in records:
        kind = record["type"]
        # The stream and the raw EventIO blobs (RUNH, TELPOS, ...) are CORSIKA 7 headers that the
        # C8 output does not have; the photon, event, run and telescope records are compared.
        if kind in ("stream", "blob"):
            continue
        meta = {
            k: v for k, v in record.get("metadata", {}).items() if k not in excluded.get(kind, ())
        }
        item = {"type": kind, "metadata": meta}
        if kind == "photons":
            item.update(
                telescope_id=record["telescope_id"],
                frame=record["frame"],
                first_index=record["first_index"],
                columns={k: np.asarray(v) for k, v in record["columns"].items()},
            )
        result.append(item)
    return result


def _pair(tmp_path, n_shower=3, n_use=3, n_tel=3, wavelength_mode="none"):
    c8 = _write_c8(tmp_path / "c8", n_shower, n_use, n_tel, wavelength_mode)
    c7 = _write_c7(tmp_path / "run.iact", n_shower, n_use, n_tel, wavelength_mode)
    from_c7 = tmp_path / "c7.pst"
    from_c8 = tmp_path / "c8.pst"
    obdeect_stream.corsika_to_stream(c7, from_c7)
    corsika8.corsika8_to_stream(c8, from_c8)
    return from_c7, from_c8


@pytest.mark.parametrize("wavelength_mode", ["none", "sampled"])
def test_c8_stream_equals_c7_stream(tmp_path, wavelength_mode):
    """Same truth through the C7 path (1205 blocks) and the C8 path: identical records."""
    from_c7, from_c8 = _pair(tmp_path, wavelength_mode=wavelength_mode)
    c7 = _normalised(_records(from_c7), C7_ONLY)
    c8 = _normalised(_records(from_c8), C8_ONLY)
    assert [r["type"] for r in c7] == [r["type"] for r in c8]
    np.testing.assert_equal(c7, c8)


def test_only_documented_keys_differ(tmp_path):
    from_c7, from_c8 = _pair(tmp_path)
    c7 = {r["type"]: r["metadata"] for r in _records(from_c7) if r["type"] in ("run", "event")}
    c8 = {r["type"]: r["metadata"] for r in _records(from_c8) if r["type"] in ("run", "event")}
    assert set(c7["run"]) - set(c8["run"]) == C7_ONLY["run"]
    assert set(c8["run"]) - set(c7["run"]) == C8_ONLY["run"]
    assert set(c7["event"]) - set(c8["event"]) == C7_ONLY["event"]
    assert set(c8["event"]) - set(c7["event"]) == C8_ONLY["event"]


def test_lambda_zero_is_band_integrated(tmp_path):
    _, from_c8 = _pair(tmp_path, wavelength_mode="none")
    wavelengths = [r["columns"]["wavelength"] for r in _records(from_c8) if r["type"] == "photons"]
    assert wavelengths and all(np.all(w == 0.0) for w in wavelengths)
    run = next(r for r in _records(from_c8) if r["type"] == "run")["metadata"]
    assert run["cherenkov_wavelength_mode"] == "none"


def test_sampled_wavelengths_are_kept(tmp_path):
    _, from_c8 = _pair(tmp_path, wavelength_mode="sampled")
    wavelengths = np.concatenate([
        r["columns"]["wavelength"] for r in _records(from_c8) if r["type"] == "photons"
    ])
    assert np.all(wavelengths >= 250.0) and np.any(wavelengths > 0)


@pytest.mark.parametrize(
    ("wavelength_mode", "wavelength", "message"),
    [
        ("none", 240.0, "must be zero"),
        ("sampled", 0.0, "sampled wavelength"),
        ("sampled", 239.75, "sampled wavelength"),
        ("sampled", 1000.25, "sampled wavelength"),
    ],
)
def test_hit_wavelengths_must_match_mode_and_band(tmp_path, wavelength_mode, wavelength, message):
    c8 = _write_c8(tmp_path / "c8", 1, 1, 1, wavelength_mode)
    path = c8 / "cherenkov" / "light.parquet"
    table = pq.read_table(path)
    values = table.column("wavelength").to_numpy().copy()
    values[0] = wavelength
    table = table.set_column(
        table.schema.get_field_index("wavelength"), "wavelength", pa.array(values)
    )
    pq.write_table(table, path)
    with pytest.raises(ValueError, match=message):
        corsika8.corsika8_to_stream(c8, tmp_path / "bad.pst")


def test_reused_cores_and_empty_telescopes(tmp_path):
    _, from_c8 = _pair(tmp_path, n_shower=2, n_use=3, n_tel=3)
    records = _records(from_c8)
    # Telescope 1 of shower 0 is used three times: its photon indices continue across the uses
    # (they restart in each event).
    second_event = [i for i, r in enumerate(records) if r["type"] == "event"][1]
    tel1 = [r for r in records[:second_event] if r["type"] == "photons" and r["telescope_id"] == 1]
    first = [r["first_index"] for r in tel1]
    rows = [r["columns"]["x"].size for r in tel1]
    assert first[0] == 0
    assert all(first[i + 1] == first[i] + rows[i] for i in range(len(first) - 1))
    # Shower 1, use 0, telescope 3 (obsId 2) has no hits: a telescope record and a zero end
    # record, and no photon chunk for it in that event.
    in_shower_1 = []
    current = None
    for record in records:
        if record["type"] == "event":
            current = record["metadata"]["event_number"]
        if current == 1 and record["type"] in ("telescope", "telescope_end", "photons"):
            in_shower_1.append(record)
    empty = [
        r
        for r in in_shower_1
        if r["type"] == "telescope_end" and r["metadata"]["telescope_id"] == 3
    ]
    assert empty[0]["metadata"]["photons"] == 0.0
    position = in_shower_1.index(
        next(
            r
            for r in in_shower_1
            if r["type"] == "telescope"
            and r["metadata"]["telescope_id"] == 3
            and r["metadata"]["array_index"] == 0
        )
    )
    assert in_shower_1[position + 1]["type"] == "telescope_end"
    # Core offsets and array indices of the uses.
    event0 = next(r["metadata"] for r in records if r["type"] == "event")
    assert event0["core_x_m"] == pytest.approx([4.0, 1.0, -2.0])
    assert event0["core_y_m"] == pytest.approx([0.0, 2.0, 4.0])
    assert event0["time_offset_ns"] == pytest.approx([TIME_OFFSET_NS] * 3)
    arrays = sorted({r["metadata"]["array_index"] for r in records if r["type"] == "telescope"})
    assert arrays == [0, 1, 2]


def test_photon_chunks_respect_max_rows(tmp_path):
    _, from_c8 = _pair(tmp_path, n_shower=1, n_use=1, n_tel=1)
    chunks = [r["columns"]["x"].size for r in _records(from_c8) if r["type"] == "photons"]
    assert len(chunks) >= 2 and max(chunks) <= obdeect_stream.max_chunk_rows
    assert sum(chunks) == 70000


def test_stream_is_valid_and_ground_plane(tmp_path):
    _, from_c8 = _pair(tmp_path)
    run = next(r for r in _records(from_c8) if r["type"] == "run")["metadata"]
    assert obdeect_stream.ground_representation(run) == "plane"
    assert run["telescope_z_m"] == pytest.approx(TEL_Z)
    assert run["telescope_r_m"] == pytest.approx(TEL_R)
    assert run["observation_level_m"] == OBSERVATION_LEVEL_M


def test_api_and_cli_match(tmp_path, capsys):
    c8 = _write_c8(tmp_path / "c8", 2, 2, 2, "none")
    api = tmp_path / "api.pst"
    corsika8.corsika8_to_stream(c8, api)
    cli_out = tmp_path / "cli.pst"
    assert cli.main(["stream", "from-corsika8", "-o", str(cli_out), str(c8)]) == 0
    assert cli_out.read_bytes() == api.read_bytes()
    assert "from-corsika8" in cli.groups()["stream"].commands


@pytest.mark.parametrize("run_key", list(corsika8.REQUIRED_RUN_KEYS))
def test_missing_run_metadata_rejected(tmp_path, run_key):
    run = {
        "run_number": RUN_NUMBER,
        "observation_level_m": OBSERVATION_LEVEL_M,
        "earth_radius_m": EARTH_RADIUS_M,
        "primary_id": 1,
        "energy_gev": ENERGY_GEV,
        "zenith_rad": ZENITH_RAD,
        "azimuth_rad": AZIMUTH_RAD,
        "refraction_applied": 0,
    }
    del run[run_key]
    c8 = _write_c8(tmp_path / "c8", 1, 1, 1, "none", run=run)
    with pytest.raises(ValueError, match=run_key):
        corsika8.corsika8_to_stream(c8, tmp_path / "bad.pst")


def test_missing_run_section_rejected(tmp_path):
    c8 = _write_c8(tmp_path / "c8", 1, 1, 1, "none", run=False)
    with pytest.raises(ValueError, match="no 'run' section"):
        corsika8.corsika8_to_stream(c8, tmp_path / "bad.pst")


def test_missing_config_metadata_rejected(tmp_path):
    c8 = _write_c8(tmp_path / "c8", 1, 1, 1, "none")
    table = pq.read_table(c8 / "cherenkov" / "light.parquet")
    pq.write_table(table.replace_schema_metadata(None), c8 / "cherenkov" / "light.parquet")
    with pytest.raises(ValueError, match="corsika8.config"):
        corsika8.corsika8_to_stream(c8, tmp_path / "bad.pst")


def test_missing_light_file_rejected(tmp_path):
    c8 = _write_c8(tmp_path / "c8", 1, 1, 1, "none", drop=("light",))
    with pytest.raises(FileNotFoundError):
        corsika8.corsika8_to_stream(c8, tmp_path / "bad.pst")


def test_wrong_column_type_rejected(tmp_path):
    c8 = _write_c8(tmp_path / "c8", 1, 1, 1, "none")
    table = pq.read_table(c8 / "cherenkov" / "light.parquet")
    table = table.set_column(
        table.schema.get_field_index("hitX"), "hitX", table.column("hitX").cast(pa.float64())
    )
    pq.write_table(table, c8 / "cherenkov" / "light.parquet")
    with pytest.raises(ValueError, match="hitX"):
        corsika8.corsika8_to_stream(c8, tmp_path / "bad.pst")


def test_missing_offsets_for_a_shower_rejected(tmp_path):
    c8 = _write_c8(tmp_path / "c8", 2, 1, 1, "none")
    table = pq.read_table(c8 / "cherenkov" / "array_offsets.parquet")
    table = table.filter(pc.not_equal(table.column("shower"), 1))
    pq.write_table(table, c8 / "cherenkov" / "array_offsets.parquet")
    with pytest.raises(ValueError, match="light.parquet has shower 1"):
        corsika8.corsika8_to_stream(c8, tmp_path / "bad.pst")


def test_rejects_direction_outside_unit_disc(tmp_path):
    c8 = _write_c8(tmp_path / "c8", 1, 1, 1, "none")
    table = pq.read_table(c8 / "cherenkov" / "light.parquet")
    dir_x = table.column("dirX").to_numpy().copy()
    dir_x[0] = 1.0
    dir_y = table.column("dirY").to_numpy().copy()
    dir_y[0] = 1.0
    table = table.set_column(table.schema.get_field_index("dirX"), "dirX", pa.array(dir_x))
    table = table.set_column(table.schema.get_field_index("dirY"), "dirY", pa.array(dir_y))
    pq.write_table(table, c8 / "cherenkov" / "light.parquet")
    with pytest.raises(ValueError, match="unit disc"):
        corsika8.corsika8_to_stream(c8, tmp_path / "bad.pst")


def test_rejects_wrong_observer_count(tmp_path):
    c8 = _write_c8(tmp_path / "c8", 1, 2, 2, "none")
    metadata = pq.read_schema(c8 / "cherenkov" / "light.parquet").metadata
    config = json.loads(metadata[b"corsika8.config"])
    del config["observers"]["obs3"]
    _set_config(c8, config)
    with pytest.raises(ValueError, match="observers must have ids"):
        corsika8.corsika8_to_stream(c8, tmp_path / "bad.pst")


def test_pyarrow_is_optional(tmp_path, monkeypatch):
    c8 = _write_c8(tmp_path / "c8", 1, 1, 1, "none")
    monkeypatch.setitem(sys.modules, "pyarrow", None)
    with pytest.raises(ImportError, match="obdeect-stream\\[corsika8\\]"):
        corsika8.corsika8_to_stream(c8, tmp_path / "bad.pst")
    assert cli.main(["stream", "from-corsika8", "-o", str(tmp_path / "x.pst"), str(c8)]) == 1


def test_cli_help_runs_without_error(capsys):
    with pytest.raises(SystemExit) as exit_info:
        corsika8.main(["--help"])
    assert exit_info.value.code == 0
    assert "from-corsika8" in capsys.readouterr().out


@pytest.mark.parametrize("missing_key", ["id", "position", "radius"])
def test_missing_observer_fields_rejected(tmp_path, missing_key):
    c8 = _write_c8(tmp_path / "c8", 1, 1, 1, "none")
    metadata = pq.read_schema(c8 / "cherenkov" / "light.parquet").metadata
    config = json.loads(metadata[b"corsika8.config"])
    del config["observers"]["obs"][missing_key]
    _set_config(c8, config)
    with pytest.raises(ValueError, match=rf"observer .*{missing_key}"):
        corsika8.corsika8_to_stream(c8, tmp_path / "bad.pst")


@pytest.mark.parametrize("name", ["light.parquet", "array_offsets.parquet"])
def test_output_aliasing_input_rejected(tmp_path, name):
    c8 = _write_c8(tmp_path / "c8", 1, 1, 1, "none")
    target = c8 / "cherenkov" / name
    link = tmp_path / "link.pst"
    link.symlink_to(target)
    before = target.read_bytes()
    for output in (target, link):
        with pytest.raises(ValueError, match="same file"):
            corsika8.corsika8_to_stream(c8, output)
    assert target.read_bytes() == before


def test_failed_conversion_keeps_earlier_output(tmp_path):
    c8 = _write_c8(tmp_path / "c8", 2, 1, 1, "none")
    table = pq.read_table(c8 / "cherenkov" / "array_offsets.parquet")
    table = table.filter(pc.not_equal(table.column("shower"), 1))
    pq.write_table(table, c8 / "cherenkov" / "array_offsets.parquet")
    output = tmp_path / "out.pst"
    output.write_bytes(b"previous output")
    with pytest.raises(ValueError, match="light.parquet has shower 1"):
        corsika8.corsika8_to_stream(c8, output)
    assert output.read_bytes() == b"previous output"
    with pytest.raises(ValueError, match="light.parquet has shower 1"):
        corsika8.corsika8_to_stream(c8, tmp_path / "new.pst")
    assert not (tmp_path / "new.pst").exists()
    assert list(tmp_path.glob("*.part")) == []


def test_output_link_target_is_replaced(tmp_path):
    c8 = _write_c8(tmp_path / "c8", 1, 1, 1, "none")
    direct = tmp_path / "direct.pst"
    corsika8.corsika8_to_stream(c8, direct)
    target = tmp_path / "target.pst"
    target.write_bytes(b"old")
    link = tmp_path / "link.pst"
    link.symlink_to(target)
    corsika8.corsika8_to_stream(c8, link)
    assert link.is_symlink()
    assert target.read_bytes() == direct.read_bytes()
    assert list(tmp_path.glob("*.part")) == []


def test_cli_stdout_matches_file(tmp_path, capfdbinary):
    c8 = _write_c8(tmp_path / "c8", 2, 2, 2, "none")
    api = tmp_path / "api.pst"
    corsika8.corsika8_to_stream(c8, api)
    assert corsika8.main([str(c8)]) == 0
    assert capfdbinary.readouterr().out == api.read_bytes()


def test_cli_stdout_staging_directory(tmp_path, capfdbinary):
    c8 = _write_c8(tmp_path / "c8", 2, 2, 2, "none")
    api = tmp_path / "api.pst"
    corsika8.corsika8_to_stream(c8, api)
    scratch = tmp_path / "scratch"
    scratch.mkdir()
    assert corsika8.main([str(c8), "--tmpdir", str(scratch)]) == 0
    assert capfdbinary.readouterr().out == api.read_bytes()
    assert list(scratch.iterdir()) == []  # the staging file is removed
    assert corsika8.main([str(c8), "--tmpdir", str(tmp_path / "missing")]) == 1


def test_core_offsets_have_the_same_sign_in_c7_and_c8_streams(tmp_path):
    """core_x_m/core_y_m are TELOFF / 100 (C7) and xOffset/yOffset (C8), both unchanged.

    The camera EventIO writer negates them to the hessio core (-TELOFF), which is then right for
    both producers.
    """
    from_c7, from_c8 = _pair(tmp_path, n_shower=2, n_use=3, n_tel=2)
    offsets = pq.read_table(tmp_path / "c8" / "cherenkov" / "array_offsets.parquet").to_pydict()
    expected = {}
    for shower, use, x, y in zip(
        offsets["shower"], offsets["useId"], offsets["xOffset"], offsets["yOffset"]
    ):
        expected.setdefault(shower, {})[use] = (x, y)
    for path in (from_c7, from_c8):
        events = [r["metadata"] for r in _records(path) if r["type"] == "event"]
        assert len(events) == 2
        for event in events:
            uses = expected[event["event_number"]]
            assert event["core_x_m"] == pytest.approx([uses[u][0] for u in sorted(uses)])
            assert event["core_y_m"] == pytest.approx([uses[u][1] for u in sorted(uses)])
    # The fixture offsets are not symmetric, so a sign error cannot cancel out.
    first = next(r["metadata"] for r in _records(from_c8) if r["type"] == "event")
    assert first["core_x_m"] == pytest.approx([4.0, 1.0, -2.0])
    assert first["core_y_m"] == pytest.approx([0.0, 2.0, 4.0])
