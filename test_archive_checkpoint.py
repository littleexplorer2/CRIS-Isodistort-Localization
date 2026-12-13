import pytest
from archive_checkpoint import compare, inventory, save


def test_checkpoint_scope_and_diffs(tmp_path):
    archive = tmp_path / "official_output"
    archive.mkdir()
    (tmp_path / "test_capture.py").write_text("tool")
    for name in ("one", "two"):
        (archive / name).write_text("a")
    files = inventory(tmp_path)
    assert len(files) == 2
    info = save(tmp_path, "before", files)
    assert not compare(tmp_path, "before", inventory(tmp_path), info["sha256"])["changed"]
    with pytest.raises(FileExistsError):
        save(tmp_path, "before", files)
    (archive / "one").write_text("b")
    (archive / "two").rename(archive / "three")
    report = compare(tmp_path, "before", inventory(tmp_path))
    assert report["missing"] == ["official_output/two"]
    assert report["added"] == ["official_output/three"]
    assert report["changed"] == ["official_output/one"]
    with pytest.raises(ValueError, match="SHA-256"):
        compare(tmp_path, "before", files, "0" * 64)
    with pytest.raises(ValueError):
        save(tmp_path, "../outside", files)
    with pytest.raises(ValueError):
        save(tmp_path, "empty", {})
