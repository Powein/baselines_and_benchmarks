"""Portable report checks. No private runs, external solvers or GPU required."""
from pathlib import Path
import shutil
import subprocess

import pytest

from sphbench.io import Paths, csv_rows, fingerprint, read_json, save_json, sha256
from sphbench.ir import build, verify_controls
from sphbench.visuals import _comparison_tables


ROOT = Path(__file__).resolve().parents[1]
REPORTS = ROOT / "docs/reports"


@pytest.fixture
def delivery(monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT / "scripts/common"))
    import verify_delivery
    return verify_delivery


def test_compact_evidence_hashes_and_git_filters(delivery):
    report = REPORTS / "dec12"
    assert {"ball_breakup", "sections", "projection_checks"} <= {p.stem for p in (report / "visual").glob("*.json")}
    delivery.check_visuals(report / "visual")
    official = {index["suite"] for index, pilot in delivery.indexed_comparisons(report) if not pilot}
    assert official == {row["suite"] for row in csv_rows(report / "runs.csv")}
    assert {(row["suite"], row["resolution"]) for row in csv_rows(report / "verification.csv")} == {
        (suite, level) for suite in official for level in ("base", "standard", "fine")}
    sources = list(report.glob("*/curves.csv")) + list(report.glob("*/comparison_table.csv"))
    jeske = REPORTS / "extended_jeske"
    for name, digest in read_json(jeske / "index.json")["sha256"].items():
        delivery.check_hash(jeske / name, digest)
        if name.endswith(".csv"):
            sources.append(jeske / name)
    sticky = REPORTS / "baseline_sticky_ipc"
    locations = {"validation": sticky / "calibrated", "strips": sticky, "dwell": REPORTS / "baseline_bridge_reference"}
    references = read_json(sticky / "demo/edit.json")["reports"]
    assert set(references) == {f"{stem}.{ext}" for stem in locations for ext in ("json", "csv")}
    for name, digest in references.items():
        source = locations[Path(name).stem] / name
        delivery.check_hash(source, digest)
        sources.append(source)
    # A working-tree checksum alone misses conversion on the first git add.
    if (ROOT / ".git").exists() and shutil.which("git"):
        names = [p.relative_to(ROOT).as_posix() for p in sources]

        def objects(*flags):
            return subprocess.check_output(["git", "hash-object", *flags, "--", *names], cwd=ROOT).splitlines()

        changed = [name for name, raw, clean in zip(names, objects("--no-filters"), objects(), strict=True)
                   if raw != clean]
        assert not changed, f"Git would change pinned bytes: {changed}"


def test_line_endings_are_deterministic_and_hashes_are_exact(delivery, tmp_path):
    path = tmp_path / "evidence.json"
    save_json(path, {"label": "液桥"})
    _comparison_tables(tmp_path, dict(case_id="test", resolution="base"),
                       [dict(solver="test", arm="one", value=1)])
    for f in (path, tmp_path / "comparison_table.csv"):
        before = sha256(f)
        raw = f.read_bytes()
        assert raw.endswith(b"\n") and b"\r" not in raw
        f.write_bytes(raw.replace(b"\n", b"\r\n"))
        with pytest.raises(ValueError, match="SHA-256 mismatch"):
            delivery.check_hash(f, before)


def test_coverage_rejects_duplicate_missing_and_unverified_arms(delivery):
    spec = dict(suite_id="s", resolution="base", arms=["a", "b"])
    m = dict(definition=spec, solvers=["cuda"], preflight={"a": True, "b": True},
             status="verified", validation_window_s=None)
    a, b = (dict(arm=arm, solver="cuda") for arm in spec["arms"])
    index = dict(suite="s", resolution="base", preflight=m["preflight"], omitted_arms=[],
                 omitted_solvers=[], runs=[a, b])
    delivery.check_coverage(index, m, "s")
    for bad in ([a], [a, b, a], [a, a]):
        with pytest.raises(ValueError, match="pair"):
            delivery.check_coverage(dict(index, runs=bad), m, "s")
    with pytest.raises(ValueError, match="preflight"):
        delivery.check_coverage(index, dict(m, preflight={"a": True, "b": None}), "s")


def test_pilot_can_be_partial_but_missing_official_arms_are_rejected(delivery, tmp_path):
    path = tmp_path / "cube_pilot"
    path.mkdir()
    gallery = {name: "unused" for name in delivery.LOCAL_FILES}
    for name in delivery.GALLERY_FILES:
        (path / name).write_bytes(b"sample")
        gallery[name] = sha256(path / name)
    (path / "curves.csv").write_bytes(b"arm,solver\n")
    save_json(path / "index.json", dict(suite="cube", omitted_arms=["dry"], omitted_solvers=[],
                                        gallery_sha256=gallery, curves_sha256=sha256(path / "curves.csv")))
    (_, pilot), = delivery.indexed_comparisons(tmp_path)
    assert pilot
    path.rename(tmp_path / "cube")
    with pytest.raises(ValueError, match="Incomplete official"):
        list(delivery.indexed_comparisons(tmp_path))


def test_matrix_checks_actual_inputs_and_frozen_protocol(delivery, tmp_path):
    spec = dict(suite_id="cube", case_id="g1_cube_to_sphere", arms=["standard"],
                baseline_arm="standard", varied_fields=[], resolution="base")
    entries = {}
    for level in ("base", "standard", "fine"):
        batch = tmp_path / "cube" / level
        bundle = build(Paths(ROOT), spec["case_id"], "standard", level, batch / "bundles/standard")
        preflight = bundle / "preflight.json"
        save_json(preflight, dict(passed=True, native=dict(active=0, free_force_l2_N=0)))
        manifest = batch / "suite_manifest.json"
        save_json(manifest, dict(definition=dict(spec, resolution=level), preflight=dict(standard=True),
                                 validation_window_s=None, status="verified",
                                 controls=verify_controls([bundle], "standard", [])))
        record = dict(sha256=fingerprint(read_json(bundle / "case.json")), preflight=sha256(preflight))
        entries[f"cube/{level}"] = dict(batch=level, manifest=sha256(manifest), bundles=dict(standard=record))
    matrix = tmp_path / "matrix.json"
    save_json(matrix, entries)
    inputs = {("cube", "standard"): entries["cube/base"]["bundles"]["standard"]["sha256"]}
    rows = delivery.verify_matrix(matrix, {"cube": spec}, inputs)
    assert len(rows) == 3 and [r["resolution"] for r in rows if r["full_window_tier"]] == ["base"]
    with pytest.raises(ValueError, match="Full-window"):
        delivery.verify_matrix(matrix, {"cube": spec}, {("cube", "standard"): "other"})
    with pytest.raises(ValueError, match="Protocol mismatch"):
        delivery.verify_matrix(matrix, {"cube": dict(spec, varied_fields=["other"])}, inputs)
    preflight.write_bytes(b"{}")
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        delivery.verify_matrix(matrix, {"cube": spec}, inputs)


def test_checkout_rebuild_is_independent_of_runs_and_preflight(delivery, tmp_path):
    paths = Paths(ROOT)
    spec = read_json(ROOT / "suites/g1_cube_to_sphere.json")
    rows, batches = [], []
    for tier in ("base", "standard", "fine"):
        bundles = [build(paths, spec["case_id"], arm, tier, tmp_path / tier / arm) for arm in spec["arms"]]
        controls = verify_controls(bundles, spec["baseline_arm"], spec["varied_fields"], spec["expected_invariants"])
        full = tier == spec["resolution"]
        batches.append(dict(suite=spec["suite_id"], resolution=tier, full_window_tier=full,
                            control_arms=len(bundles), controls_sha256=fingerprint(controls)))
        if full:
            for bundle in bundles:
                rows.append(dict(suite=spec["suite_id"], resolution=tier, arm=bundle.name,
                                 solver=spec["solvers"][0], case_sha256=fingerprint(read_json(bundle / "case.json"))))
    report = tmp_path / "report"
    delivery.publish(None, (rows, batches, {}), report)
    assert delivery.check_inputs(report, paths) == (3, 3 * len(rows))
    delivery.publish(None, (rows[:-1], batches, {}), tmp_path / "missing")
    with pytest.raises(ValueError, match="full-window input"):
        delivery.check_inputs(tmp_path / "missing", paths)
    batches[0]["controls_sha256"] = "stale"
    delivery.publish(None, (rows, batches, {}), tmp_path / "stale")
    with pytest.raises(ValueError, match="Changed inputs"):
        delivery.check_inputs(tmp_path / "stale", paths)


def test_totals_count_each_movie_once_and_only_native_segments(delivery, tmp_path):
    native = dict(suite="pair", arm="wet", run="a", solver="sphipc_cuda", peak_vram_mib=10.,
                  accepted=5, rejected=1, newton_total=8, newton_max=3, max_mass_check_error_kg=0.,
                  review_frames=6, movie_frames=12, births=None, liquid_slots=2,
                  active_mass_drift_rel=0., wall_s=2.)
    external = dict(native, run="b", solver="jeske23", accepted=None, wall_s=1.)
    rows = [native, external]
    totals = delivery.totals(rows, {"one"}, {"ply": 12})
    assert (totals["movie_frames"], totals["reviews"], totals["cuda_accepted"]) == (12, 12, 5)
    with pytest.raises(ValueError, match="fingerprint"):
        delivery.totals(rows, {"one", "two"}, {})
    with pytest.raises(ValueError, match="Duplicate run"):
        delivery.totals([native, native], {"one"}, {})
    tables = rows, [dict(suite="pair")], totals
    out = tmp_path / "tables"
    delivery.publish(tmp_path, tables, out)
    delivery.publish(out, tables)
    assert list(csv_rows(out / "runs.csv"))[1]["accepted"] == "N/A"
    with pytest.raises(FileExistsError):
        delivery.publish(tmp_path, tables, out)
    (out / "totals.json").write_bytes(b"{}")
    with pytest.raises(ValueError, match="totals"):
        delivery.publish(out, tables)
