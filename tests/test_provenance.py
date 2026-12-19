from protease_pockets.provenance import StepManifest, StepStore, sha256_file


def test_step_resume_logic(tmp_path):
    store = StepStore(tmp_path)
    out = tmp_path / "out.txt"
    out.write_text("result")
    m = StepManifest(step="demo", key="all", inputs={"in": "abc"}, config_hash="c1")
    assert not store.is_current(m)
    store.save(m, [out])
    assert store.is_current(StepManifest(step="demo", key="all", inputs={"in": "abc"}, config_hash="c1"))
    # changed config -> rerun
    assert not store.is_current(StepManifest(step="demo", key="all", inputs={"in": "abc"}, config_hash="c2"))
    # modified output -> rerun
    out.write_text("tampered")
    assert not store.is_current(StepManifest(step="demo", key="all", inputs={"in": "abc"}, config_hash="c1"))


def test_sha256(tmp_path):
    p = tmp_path / "x"
    p.write_bytes(b"abc")
    assert sha256_file(p) == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"


def test_git_dirty_ignores_untracked_files(tmp_path):
    import subprocess

    from protease_pockets.provenance import git_commit

    def git(*a):
        subprocess.run(["git", "-C", str(tmp_path), *a], check=True, capture_output=True)

    git("init", "-q")
    git("-c", "user.email=t@t", "-c", "user.name=t", "commit", "-q", "--allow-empty", "-m", "init")
    (tmp_path / "tracked.txt").write_text("a")
    git("add", "tracked.txt")
    git("-c", "user.email=t@t", "-c", "user.name=t", "commit", "-q", "-m", "add")
    (tmp_path / "output.json").write_text("{}")             # untracked output of a run
    assert git_commit(tmp_path)["dirty"] is False
    (tmp_path / "tracked.txt").write_text("b")               # modified tracked file
    assert git_commit(tmp_path)["dirty"] is True
