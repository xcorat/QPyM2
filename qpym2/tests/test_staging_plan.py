import pytest

from qpym2.run.staging_plan import build_staging_tasks, staging_preview


def _configs(tmp_path):
    bkg_dir = tmp_path / "background"
    ndbd_dir = tmp_path / "ndbd"
    data_dir = tmp_path / "data"
    output_dir = tmp_path / "staging"
    for path in (bkg_dir, ndbd_dir, data_dir):
        path.mkdir()

    return (
        {
            "version": 2,
            "outpath": str(output_dir),
            "cuts": "Multiplicity == 2 && (TotalEnergy - Energy) > 140",
            "coverage": {"min_detector_energy": 140},
            "qroot": {"tree_name": "outTree"},
            "treename": "uvtree",
            "out_cols": ["u0", "v0", "ch1", "ch2", "ds", "t"],
            "output_paths": {"ndbd_mc": str(output_dir / "ndbd.root")},
        },
        {"inpath": str(bkg_dir), "extra_cuts": "true"},
        {"inpath": str(ndbd_dir), "fname": "0vbb_*.root", "out_fname": "ndbd.root"},
        {"inpath": str(data_dir), "fname": "reduced.root", "out_fname": "data.root"},
        bkg_dir,
        ndbd_dir,
        data_dir,
    )


def test_build_staging_tasks_expands_sources_deterministically(tmp_path):
    staging_cfg, mc_cfg, ndbd_cfg, data_cfg, bkg_dir, ndbd_dir, data_dir = _configs(tmp_path)
    (bkg_dir / "z.root").touch()
    (bkg_dir / "a.root").touch()
    (ndbd_dir / "0vbb_b.root").touch()
    (ndbd_dir / "0vbb_a.root").touch()
    (data_dir / "reduced.root").touch()
    jags_path = tmp_path / "jags.h5"
    jags_path.touch()

    def read_jags(_path):
        return {"fname": ["z.root", "a.root"]}, None

    tasks = build_staging_tasks(
        staging_cfg, mc_cfg, ndbd_cfg, data_cfg, str(jags_path), jags_reader=read_jags
    )

    assert [task.role for task in tasks] == ["bkg_mc", "bkg_mc", "ndbd_mc", "data"]
    assert tasks[0].sources == ("a.root",)
    assert tasks[1].sources == ("z.root",)
    assert tasks[2].sources == ("0vbb_a.root", "0vbb_b.root")
    assert tasks[2].output_path == str(tmp_path / "staging" / "ndbd.root")
    assert all("(TotalEnergy - Energy) > 140" in task.filters[0] for task in tasks)

    preview = staging_preview(staging_cfg, tasks)
    assert preview["writes_performed"] is False
    assert len(preview["tasks"]) == 4
    assert not (tmp_path / "staging").exists()


def test_missing_background_source_fails_before_planning(tmp_path):
    staging_cfg, mc_cfg, ndbd_cfg, data_cfg, bkg_dir, _, _ = _configs(tmp_path)
    jags_path = tmp_path / "jags.h5"
    jags_path.touch()

    with pytest.raises(FileNotFoundError, match="background MC source"):
        build_staging_tasks(
            staging_cfg,
            mc_cfg,
            ndbd_cfg,
            data_cfg,
            str(jags_path),
            include_roles=("bkg_mc",),
            jags_reader=lambda _path: ({"fname": ["missing.root"]}, None),
        )


def test_unmatched_ndbd_pattern_and_missing_data_fail(tmp_path):
    staging_cfg, mc_cfg, ndbd_cfg, data_cfg, _, _, data_dir = _configs(tmp_path)
    with pytest.raises(FileNotFoundError, match="matched no files"):
        build_staging_tasks(
            staging_cfg,
            mc_cfg,
            ndbd_cfg,
            data_cfg,
            str(tmp_path / "unused.h5"),
            include_roles=("ndbd_mc",),
        )

    with pytest.raises(FileNotFoundError, match="reduced data source"):
        build_staging_tasks(
            staging_cfg,
            mc_cfg,
            ndbd_cfg,
            data_cfg,
            str(tmp_path / "unused.h5"),
            include_roles=("data",),
        )
