"""Native Fei et al. tests require neither the upstream checkout nor a C++ toolchain."""

import hashlib
import io
import math
from pathlib import Path
import struct
import xml.etree.ElementTree as ET

import numpy as np
import pytest


@pytest.fixture
def wc(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1]))
    from scripts.wetcloth import summarize
    return summarize


def test_xml_controls(wc, monkeypatch):
    from scripts.wetcloth import reproduce
    source = (b'<scene>\r\n<restContactAngle value="1.5707963268"/>'
              b'<distancefield usage="source" radius="1.44"/></scene>')
    with pytest.raises(ValueError, match="Unexpected upstream"):
        reproduce.scene_for(source, "native")
    monkeypatch.setattr(reproduce, "SCENE_SHA", hashlib.sha256(source.replace(b"\r", b"")).hexdigest())
    assert reproduce.scene_for(source, "native") == reproduce.scene_for(source, "repeat") == source
    wet = ET.fromstring(reproduce.scene_for(source, "wet"))
    assert float(wet[0].get("value")) == pytest.approx(math.radians(40.8))
    assert wet[1].attrib == ET.fromstring(source)[1].attrib
    assert reproduce.scene_for(source, "dry").replace(b' sampled="0"', b'') == source


def test_header_checks_actual_parsed_flags(wc):
    raw = b"WC1 0.0002 0.288 19602 1.5707963268 0.99 72 0 1 1 1 1 12\n"
    assert wc.read_header(io.BytesIO(raw), "native")["surface_tension"] == 0
    with pytest.raises(ValueError):
        wc.read_header(io.BytesIO(raw), "wet")
    with pytest.raises(ValueError):
        wc.read_header(io.BytesIO(raw.replace(b"72 0", b"72 1")), "native")


def test_trace_resampling_and_volume_weights(wc):
    cloth = [[0, -.5, 0, 0, 0, 0, .001]]
    free = [[0, 2, 0, 0, -1, 0, .25], [0, 4, 0, 0, -5, 0, .75]]
    data = (struct.pack("<iii", 0, 1, 2) + np.asarray(cloth + free, "<f8").tobytes()
            + struct.pack("<iii", 1, 1, 1) + np.asarray(cloth + free[:1], "<f8").tobytes())
    first, second = wc.frames(io.BytesIO(data), 1, n=1)
    assert len(second[2]) == 1
    row = wc.measure(first[1], first[2], [0])
    assert row["cloth_ul"] == 1 and row["center_down_mm"] == 5
    assert row["free_y_mm"] == 35 and row["free_vy_mm_s"] == -40
    assert row["total_ml"] == pytest.approx(1.001)
    assert wc.measure(first[1], first[2][:0], [0])["free_y_mm"] is None


def test_trace_rejects_partial_and_nonfinite_data(wc):
    frame = struct.pack("<iii7d", 0, 1, 0, *([0.] * 7))
    for invalid in (frame[:-1], frame + b"x", frame[:-8] + struct.pack("<d", math.nan),
                    frame[:-8] + struct.pack("<d", -1.), struct.pack("<i", 1) + frame[4:]):
        with pytest.raises(ValueError):
            list(wc.frames(io.BytesIO(invalid), 0, n=1))


def test_volume_log_cross_check(wc):
    log = ("# sub-step: (1)\n[amg pcg total iter: 1, res: 0]\n"
           "Liquid Vol, 0.002, 3.0, 3.002\n[pcr total iter: 7, res: 1e-7/1e-6, abs. res: 0]\n")
    rows = [dict(free_particles=2), dict(cloth_ul=2, free_ml=3, total_ml=3.002)]
    assert wc.check_log(log, rows)["max_pcr_iterations"] == 7
    with pytest.raises(ValueError, match="disagrees"):
        wc.check_log(log.replace("0.002, 3.0", "3.0, 0.002"), rows)
    with pytest.raises(ValueError, match="warning"):
        wc.check_log(log + "WARNING: AMG PCG solve failed!", rows)
    with pytest.raises(ValueError, match="pressure"):
        wc.check_log(log.replace("amg pcg", "missing"), rows)


def test_pairing_rejects_changed_initial_condition(wc):
    state = dict(exe_sha256="exe", tbb_sha256="tbb", initial_cloth_sha256="cloth",
                 initial_fluid_sha256="water")
    metadata = {arm: state.copy() for arm in wc.ARMS}
    metadata["dry"]["initial_fluid_sha256"] = "empty"
    curves = {arm: [dict(center_down_mm=2, cloth_ul=0, free_y_mm=-1)] for arm in wc.ARMS}
    curves["dry"][0]["center_down_mm"] = 1
    assert wc.compare(metadata, curves)["native_minus_dry_center_down_mm"]["final"] == 1
    metadata["wet"]["initial_fluid_sha256"] = "changed"
    with pytest.raises(ValueError, match="initial_fluid"):
        wc.compare(metadata, curves)
