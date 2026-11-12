import array
import json
from pathlib import Path

import pytest

from qpym2.io import rdf as rdf_io
from qpym2.io import staging_writer
from qpym2.run.run_create_staging import execute_staging
from qpym2.run.staging_plan import StagingTask


def _write_raw_file(path, events, missing=(), tree_name="raw"):
    ROOT = pytest.importorskip("ROOT")
    root_file = ROOT.TFile(str(path), "RECREATE")
    tree = ROOT.TTree(tree_name, tree_name)
    buffers = {
        "Energy": (array.array("d", [0.0]), "D"),
        "TotalEnergy": (array.array("d", [0.0]), "D"),
        "Channel1": (array.array("i", [0]), "I"),
        "Channel2": (array.array("i", [0]), "I"),
        "Dataset": (array.array("i", [0]), "I"),
        "Time": (array.array("d", [0.0]), "D"),
    }
    for name, (buffer, leaf_type) in buffers.items():
        if name not in missing:
            tree.Branch(name, buffer, f"{name}/{leaf_type}")
    for event in events:
        for name, (buffer, _) in buffers.items():
            if name not in missing:
                buffer[0] = event[name]
        tree.Fill()
    tree.Write()
    root_file.Close()


def _config(output_dir):
    return {
        "version": 7,
        "outpath": str(output_dir),
        "qroot": {
            "tree_name": "raw",
            "energy_var": "Energy",
            "esum_var": "TotalEnergy",
            "channel_vars": ["Channel1", "Channel2"],
            "dataset_var": "Dataset",
            "time_var": "Time",
        },
        "treename": "uvtree",
        "out_cols": ["u0", "v0", "ch1", "ch2", "ds", "t"],
        "coverage": {"min_detector_energy": 100},
    }


def _task(source, output, filters=("Energy > TotalEnergy/2", "(TotalEnergy - Energy) > 100")):
    return StagingTask(
        task_id="data:synthetic",
        role="data",
        sources=(Path(source).name,),
        input_paths=(str(source),),
        output_path=str(output),
        filters=filters,
    )


def _events():
    return [
        {
            "Energy": 1300.0,
            "TotalEnergy": 2500.0,
            "Channel1": 2,
            "Channel2": 3,
            "Dataset": 3601,
            "Time": 12.5,
        },
        {
            "Energy": 1000.0,
            "TotalEnergy": 2500.0,
            "Channel1": 4,
            "Channel2": 5,
            "Dataset": 3601,
            "Time": 13.5,
        },
        {
            "Energy": 2400.0,
            "TotalEnergy": 2500.0,
            "Channel1": 6,
            "Channel2": 7,
            "Dataset": 3601,
            "Time": 14.5,
        },
    ]


def test_stage_writes_and_validates_root_output(tmp_path):
    ROOT = pytest.importorskip("ROOT")
    source = tmp_path / "raw.root"
    output = tmp_path / "staging" / "data.root"
    _write_raw_file(source, _events())

    result = execute_staging(_config(output.parent), [_task(source, output)])[0]

    assert result["output"]["input_count"] == 3
    assert result["output"]["selected_count"] == 1
    assert result["output"]["output_count"] == 1
    assert result["contract"]["transformations"] == [
        staging_writer.STAGING_TRANSFORMATION_ID
    ]
    assert [branch["name"] for branch in result["output"]["schema"]] == [
        "u0",
        "v0",
        "ch1",
        "ch2",
        "ds",
        "t",
    ]
    assert [branch["types"] for branch in result["output"]["schema"]] == [
        ["Double_t"],
        ["Double_t"],
        ["Int_t"],
        ["Int_t"],
        ["Int_t"],
        ["Double_t"],
    ]
    assert Path(f"{output}.staging.json").is_file()
    assert json.loads(Path(f"{output}.staging.json").read_text()) == result

    root_file = ROOT.TFile.Open(str(output), "READ")
    tree = root_file.Get("uvtree")
    assert tree.GetEntries() == 1
    tree.GetEntry(0)
    assert tree.u0 == pytest.approx(2500 / 2**0.5)
    assert tree.v0 == pytest.approx(100 / 2**0.5)
    assert tree.ch1 == 2
    assert tree.ch2 == 3
    assert tree.ds == 3601
    assert tree.t == 12.5
    root_file.Close()


def test_zero_selected_events_are_written_as_valid_tree(tmp_path):
    ROOT = pytest.importorskip("ROOT")
    source = tmp_path / "raw.root"
    output = tmp_path / "staging" / "empty.root"
    _write_raw_file(source, _events())

    result = execute_staging(
        _config(output.parent), [_task(source, output, filters=("false",))]
    )[0]

    assert result["output"]["selected_count"] == 0
    assert result["output"]["output_count"] == 0
    root_file = ROOT.TFile.Open(str(output), "READ")
    assert root_file.Get("uvtree").GetEntries() == 0
    root_file.Close()


def test_multiple_input_files_are_staged_as_one_task(tmp_path):
    pytest.importorskip("ROOT")
    sources = [tmp_path / "first.root", tmp_path / "second.root"]
    for source in sources:
        _write_raw_file(source, _events())
    output = tmp_path / "staging" / "ndbd.root"
    task = StagingTask(
        task_id="ndbd_mc",
        role="ndbd_mc",
        sources=tuple(source.name for source in sources),
        input_paths=tuple(str(source) for source in sources),
        output_path=str(output),
        filters=("Energy > TotalEnergy/2", "(TotalEnergy - Energy) > 100"),
    )

    result = execute_staging(_config(output.parent), [task])[0]

    assert result["output"]["input_count"] == 6
    assert result["output"]["selected_count"] == 2
    assert result["output"]["output_count"] == 2


def test_missing_required_input_branch_fails_before_output(tmp_path):
    source = tmp_path / "raw.root"
    output = tmp_path / "staging" / "data.root"
    _write_raw_file(source, _events(), missing=("Channel2",))

    with pytest.raises(RuntimeError, match="Invalid input.*data:synthetic"):
        execute_staging(_config(output.parent), [_task(source, output)])
    assert not output.parent.exists()


def test_missing_input_tree_fails_before_output(tmp_path):
    source = tmp_path / "raw.root"
    output = tmp_path / "staging" / "data.root"
    _write_raw_file(source, _events(), tree_name="wrong_tree")

    with pytest.raises(RuntimeError, match="Invalid input.*data:synthetic") as error:
        execute_staging(_config(output.parent), [_task(source, output)])

    assert "tree 'raw' is missing" in str(error.value.__cause__)
    assert not output.parent.exists()


def test_output_schema_rejects_missing_branch(tmp_path):
    ROOT = pytest.importorskip("ROOT")
    path = tmp_path / "malformed.root"
    root_file = ROOT.TFile(str(path), "RECREATE")
    tree = ROOT.TTree("uvtree", "uvtree")
    value = array.array("d", [0.0])
    tree.Branch("u0", value, "u0/D")
    tree.Write()
    root_file.Close()

    with pytest.raises(ValueError, match="branch schema mismatch"):
        staging_writer._output_schema(path, "uvtree", ["u0", "v0"])


def test_unreadable_input_file_fails_before_output(tmp_path):
    pytest.importorskip("ROOT")
    source = tmp_path / "not-a-root-file.root"
    output = tmp_path / "staging" / "data.root"
    source.write_text("not a ROOT file")

    with pytest.raises(RuntimeError, match="Invalid input.*data:synthetic") as error:
        execute_staging(_config(output.parent), [_task(source, output)])

    assert str(source) in str(error.value.__cause__)
    assert not output.parent.exists()


def test_existing_output_requires_explicit_overwrite(tmp_path):
    source = tmp_path / "raw.root"
    output = tmp_path / "staging" / "data.root"
    _write_raw_file(source, _events())
    output.parent.mkdir()
    output.write_text("existing")

    with pytest.raises(FileExistsError, match="--overwrite"):
        execute_staging(_config(output.parent), [_task(source, output)])


def test_explicit_overwrite_rebuilds_existing_output(tmp_path):
    source = tmp_path / "raw.root"
    output = tmp_path / "staging" / "data.root"
    _write_raw_file(source, _events())
    output.parent.mkdir()
    output.write_text("old output")

    result = execute_staging(
        _config(output.parent), [_task(source, output)], overwrite=True
    )[0]

    assert result["output"]["output_count"] == 1
    assert output.is_file()
    assert Path(f"{output}.staging.json").is_file()


def test_create_rdf_propagates_snapshot_errors(monkeypatch, tmp_path):
    class SnapshotFailure:
        def Snapshot(self, *_args):
            raise OSError("disk full")

    monkeypatch.setattr(rdf_io, "read_rdf", lambda *_args, **_kwargs: SnapshotFailure())

    with pytest.raises(OSError, match="disk full"):
        rdf_io.create_rdf("in.root", "raw", str(tmp_path / "out.root"), "uvtree")


def test_create_rdf_returns_written_entry_count(monkeypatch, tmp_path):
    class Count:
        def GetValue(self):
            return 3

    class SnapshotResult:
        def Count(self):
            return Count()

    class FakeRDF:
        def Snapshot(self, *_args):
            return SnapshotResult()

    monkeypatch.setattr(rdf_io, "read_rdf", lambda *_args, **_kwargs: FakeRDF())

    assert rdf_io.create_rdf("in.root", "raw", str(tmp_path / "out.root"), "uvtree") == 3


def _mock_input_metadata(monkeypatch):
    monkeypatch.setattr(
        staging_writer,
        "_input_info",
        lambda path, _tree, _branches: {
            "path": path,
            "size_bytes": 1,
            "mtime_ns": 1,
            "entries": 3,
        },
    )


def test_contract_changes_when_transformation_id_changes(monkeypatch, tmp_path):
    source = tmp_path / "raw.root"
    output = tmp_path / "staging" / "data.root"
    staging_cfg = _config(output.parent)
    task = _task(source, output)

    original_contract = staging_writer._contract(staging_cfg, task)
    monkeypatch.setattr(
        staging_writer, "STAGING_TRANSFORMATION_ID", "qroot_m2_to_uvtree_v2"
    )

    updated_contract = staging_writer._contract(staging_cfg, task)

    assert original_contract != updated_contract
    assert updated_contract["transformations"] == ["qroot_m2_to_uvtree_v2"]


def test_legacy_manifest_is_reported_as_different_contract(tmp_path, capsys):
    output = tmp_path / "staging" / "data.root"
    output.parent.mkdir()
    output.write_bytes(b"existing staged output")
    manifest_path = Path(f"{output}.staging.json")
    manifest_path.write_text(json.dumps({"contract": {"version": 7}}))
    task = _task(tmp_path / "raw.root", output)
    contract = {
        "version": 7,
        "transformations": [staging_writer.STAGING_TRANSFORMATION_ID],
    }

    staging_writer._check_destination(task, contract, overwrite=True)

    assert "different or unreadable contract" in capsys.readouterr().out


def test_snapshot_failure_does_not_publish_or_leave_temporary_files(
    monkeypatch, tmp_path
):
    source = tmp_path / "raw.root"
    output = tmp_path / "staging" / "data.root"
    _mock_input_metadata(monkeypatch)

    def fail_snapshot(**_kwargs):
        raise OSError("snapshot failed")

    monkeypatch.setattr(staging_writer, "create_rdf", fail_snapshot)

    with pytest.raises(RuntimeError, match="task data:synthetic.*raw.root") as error:
        execute_staging(_config(output.parent), [_task(source, output)])

    assert isinstance(error.value.__cause__, OSError)
    assert not output.exists()
    assert not Path(f"{output}.staging.json").exists()
    assert not list(output.parent.glob(".*.tmp.root"))
    assert not list(output.parent.glob(".*.manifest.tmp"))


def test_invalid_output_schema_does_not_publish_output_or_manifest(
    monkeypatch, tmp_path
):
    source = tmp_path / "raw.root"
    output = tmp_path / "staging" / "data.root"
    _mock_input_metadata(monkeypatch)
    monkeypatch.setattr(staging_writer, "create_rdf", lambda **_kwargs: 0)

    def fail_validation(*_args):
        raise ValueError("malformed output schema")

    monkeypatch.setattr(staging_writer, "_output_schema", fail_validation)

    with pytest.raises(RuntimeError, match="Staging task data:synthetic failed") as error:
        execute_staging(_config(output.parent), [_task(source, output)])

    assert isinstance(error.value.__cause__, ValueError)
    assert "malformed output schema" in str(error.value.__cause__)
    assert not output.exists()
    assert not Path(f"{output}.staging.json").exists()
    assert not list(output.parent.glob(".*.tmp.root"))
    assert not list(output.parent.glob(".*.manifest.tmp"))


def test_output_count_mismatch_is_not_published(monkeypatch, tmp_path):
    source = tmp_path / "raw.root"
    output = tmp_path / "staging" / "data.root"
    _mock_input_metadata(monkeypatch)
    monkeypatch.setattr(staging_writer, "create_rdf", lambda **_kwargs: 0)
    monkeypatch.setattr(staging_writer, "_output_schema", lambda *_args: (1, []))

    with pytest.raises(RuntimeError, match="Staging task data:synthetic failed"):
        execute_staging(_config(output.parent), [_task(source, output)])

    assert not output.exists()
    assert not Path(f"{output}.staging.json").exists()
