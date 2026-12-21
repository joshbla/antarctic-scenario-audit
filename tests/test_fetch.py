"""Zero-network tests for data/inputs.toml and antarctic_drift.fetch."""

from __future__ import annotations

import gzip
import hashlib
import io
import os
import re
import tarfile
import urllib.request
from pathlib import Path, PurePosixPath

import pytest

from antarctic_drift import fetch as f

HEX64_RE = re.compile(r"\b[0-9a-f]{64}\b")


def _make_tar_bytes(
    entries: list[tuple[str, bytes, int, str]] | dict[str, bytes],
) -> bytes:
    """Create tar bytes from a dict of regular files or list of (name, data, tar_type, linkname)."""
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w") as tar:
        if isinstance(entries, dict):
            items = [(name, payload, tarfile.REGTYPE, "") for name, payload in entries.items()]
        else:
            items = entries
        for name, payload, tar_type, linkname in items:
            info = tarfile.TarInfo(name=name)
            info.type = tar_type
            if tar_type in (tarfile.SYMTYPE, tarfile.LNKTYPE):
                info.linkname = linkname
                tar.addfile(info)
            else:
                info.size = len(payload)
                tar.addfile(info, io.BytesIO(payload))
    return buf.getvalue()


def _corrupt_gzip_bytes() -> bytes:
    """Valid gzip header with invalid deflate payload that raises zlib.error on read."""
    return b"\x1f\x8b\x08\x00\x00\x00\x00\x00\x00\x03\xff\xff\xff\xff"


def test_manifest_matches_source_docs_pairs_bidirectionally():
    manifest = f.load_manifest()
    by_doc: dict[str, list[tuple[str, str]]] = {}
    for item in manifest.files:
        by_doc.setdefault(item.source_doc, []).append((PurePosixPath(item.path).name, item.sha256))
    for archive in manifest.mgds_archives:
        for member in archive.members:
            by_doc.setdefault(archive.source_doc, []).append((PurePosixPath(member.path).name, member.sha256))
    for bundle in manifest.bundles:
        by_doc.setdefault(bundle.source_doc, []).append((bundle.directory, bundle.sha256))

    expected_docs = {
        "data/SOURCES.md",
        "docs/research/eligibility.md",
        "docs/research/cessation.md",
    }
    assert set(by_doc) == expected_docs

    # 1. docs/research/cessation.md: combined bundle digest + directory name.
    cessation_text = (f.ROOT / "docs/research/cessation.md").read_text(encoding="utf-8")
    cessation_hashes = set(HEX64_RE.findall(cessation_text))
    assert cessation_hashes == {sha for _, sha in by_doc["docs/research/cessation.md"]}
    assert "data/raw/cessation" in cessation_text

    # 2. docs/research/eligibility.md: filename/hash pairs per line.
    elig_text = (f.ROOT / "docs/research/eligibility.md").read_text(encoding="utf-8")
    elig_pairs = dict(by_doc["docs/research/eligibility.md"])
    assert set(HEX64_RE.findall(elig_text)) == set(elig_pairs.values())
    _assert_line_paired(elig_text, elig_pairs, "docs/research/eligibility.md")

    # 3. data/SOURCES.md: two ordered text blocks (mmc1-4 and Mendeley) + per-line pairing for all others.
    sources_text = (f.ROOT / "data/SOURCES.md").read_text(encoding="utf-8")
    sources_pairs = dict(by_doc["data/SOURCES.md"])
    assert set(HEX64_RE.findall(sources_text)) == set(sources_pairs.values())

    text_blocks = re.findall(r"```text\n(.*?)```", sources_text, flags=re.DOTALL)
    assert len(text_blocks) == 2
    mmc_order = ["mmc1.mp4", "mmc2.mp4", "mmc3.mp4", "mmc4.mp4"]
    mendeley_order = [
        "ReadMe.txt",
        "1_Pangea_Ultima.rot",
        "2_Novopangea.rot",
        "3_Aurica.rot",
        "4_Amasia.rot",
    ]
    assert [line.strip() for line in text_blocks[0].strip().splitlines()] == [sources_pairs[n] for n in mmc_order]
    assert [line.strip() for line in text_blocks[1].strip().splitlines()] == [sources_pairs[n] for n in mendeley_order]

    sources_without_blocks = re.sub(r"```text\n.*?```", "", sources_text, flags=re.DOTALL)
    inline_pairs = {name: sha for name, sha in sources_pairs.items() if name not in set(mmc_order + mendeley_order)}
    assert set(HEX64_RE.findall(sources_without_blocks)) == set(inline_pairs.values())
    _assert_line_paired(sources_without_blocks, inline_pairs, "data/SOURCES.md")


def _assert_line_paired(doc_text: str, name_to_sha: dict[str, str], doc_label: str) -> None:
    """Verify every hash in doc_text is immediately preceded on the same line by its exact filename."""
    sha_to_name = {sha: name for name, sha in name_to_sha.items()}
    all_names = list(name_to_sha)
    matched: set[str] = set()
    for line in doc_text.splitlines():
        prev_end = 0
        for m in HEX64_RE.finditer(line):
            sha = m.group(0)
            expected_name = sha_to_name[sha]
            prefix = line[prev_end : m.start()]
            prev_end = m.end()
            assert expected_name in prefix, f"{doc_label}: expected {expected_name!r} before {sha[:12]} in {line!r}"
            other_names = [n for n in all_names if n != expected_name and n in prefix and n not in expected_name]
            assert not other_names, f"{doc_label}: ambiguous filenames {other_names} before {sha[:12]} in {line!r}"
            matched.add(expected_name)
    assert matched == set(name_to_sha)


def test_manifest_matches_mendeley_readme_atlantic_and_cessation_spec():
    manifest = f.load_manifest()

    readme = (f.ROOT / "README.md").read_text(encoding="utf-8")
    mendeley_files = [item for item in manifest.files if item.path.startswith("davies-check/")]
    assert len(mendeley_files) == 5
    for item in mendeley_files:
        assert item.retrieval == "manual"
        assert item.required is True
        file_uuid = item.url.split("/files/")[1].split("/file_downloaded")[0]
        assert file_uuid in readme
        assert Path(item.path).name in readme

    atlantic = next(a for a in manifest.mgds_archives if a.id == "atlantic-surveys")
    assert atlantic.required is True
    assert atlantic.dataset_urls == (
        "https://www.marine-geo.org/tools/datasets/29892",
        "https://www.marine-geo.org/tools/datasets/29893",
        "https://www.marine-geo.org/tools/datasets/29894",
    )

    cessation = next(b for b in manifest.bundles if b.id == "cessation")
    assert len(cessation.items) == 22
    assert len({item.filename for item in cessation.items}) == 22


def test_manifest_validation_rejects_bad_schema_and_normalized_duplicates(tmp_path):
    sha = "0" * 64
    cases = [
        (
            "Unsafe relative path",
            f'mgds_archives = []\nbundles = []\n[[files]]\npath = "../escape.txt"\nurl = "https://e.test/a"\nsha256 = "{sha}"\nrequired = true\nretrieval = "http"\nsource_doc = "doc"\n',
        ),
        (
            "Duplicate target path",
            f'mgds_archives = []\nbundles = []\n'
            f'[[files]]\npath = "./sub//a.txt"\nurl = "https://e.test/a"\nsha256 = "{sha}"\nrequired = true\nretrieval = "http"\nsource_doc = "doc"\n'
            f'[[files]]\npath = "sub/a.txt"\nurl = "https://e.test/b"\nsha256 = "{sha}"\nrequired = true\nretrieval = "http"\nsource_doc = "doc"\n',
        ),
        (
            "collides with directory prefix",
            f'mgds_archives = []\nbundles = []\n'
            f'[[files]]\npath = "sub"\nurl = "https://e.test/a"\nsha256 = "{sha}"\nrequired = true\nretrieval = "http"\nsource_doc = "doc"\n'
            f'[[files]]\npath = "sub/a.txt"\nurl = "https://e.test/b"\nsha256 = "{sha}"\nrequired = true\nretrieval = "http"\nsource_doc = "doc"\n',
        ),
    ]
    for idx, (pattern, text) in enumerate(cases):
        bad_toml = tmp_path / f"bad_{idx}.toml"
        bad_toml.write_text(text, encoding="utf-8")
        with pytest.raises(ValueError, match=pattern):
            f.load_manifest(bad_toml)


def test_parser_disallows_flag_abbreviation():
    parser = f.build_parser()
    with pytest.raises(SystemExit):
        parser.parse_args(["--accept-mgds"])
    args = parser.parse_args(["--accept-mgds-terms"])
    assert args.accept_mgds_terms is True


def test_https_only_redirect_handler():
    handler = f._HttpsOnlyRedirectHandler()
    req = urllib.request.Request("https://example.test/start")

    for bad_url in ("http://example.test/downgrade", "file:///etc/passwd", "ftp://example.test/x"):
        with pytest.raises(f._RedirectProtocolError):
            handler.redirect_request(req, None, 302, "Found", {}, bad_url)

    ok_abs = handler.redirect_request(req, None, 302, "Found", {}, "https://cdn.example.test/file")
    assert ok_abs is not None and ok_abs.full_url == "https://cdn.example.test/file"
    ok_rel = handler.redirect_request(req, None, 302, "Found", {}, "/next/file")
    assert ok_rel is not None and ok_rel.full_url == "https://example.test/next/file"


def test_cli_verify_only_exit_codes_and_no_staging_dir(tmp_path, capsys):
    content = b"verified payload"
    digest = hashlib.sha256(content).hexdigest()
    manifest_path = tmp_path / "inputs.toml"
    manifest_path.write_text(
        f'mgds_archives = []\nbundles = []\n[[files]]\npath = "a.txt"\nurl = "https://example.test/a.txt"\nsha256 = "{digest}"\nrequired = true\nretrieval = "http"\nsource_doc = "data/SOURCES.md"\n',
        encoding="utf-8",
    )
    raw_dir = tmp_path / "raw"
    rc_missing = f.main(["--verify-only", "--manifest", str(manifest_path), "--raw-dir", str(raw_dir)])
    assert rc_missing == 1
    assert "Failed (1):" in capsys.readouterr().out
    assert not raw_dir.exists()

    raw_dir.mkdir()
    (raw_dir / "a.txt").write_bytes(content)
    rc_ok = f.main(["--verify-only", "--manifest", str(manifest_path), "--raw-dir", str(raw_dir)])
    assert rc_ok == 0
    assert "Already present (1):" in capsys.readouterr().out
    assert [p.name for p in raw_dir.iterdir()] == ["a.txt"]


def test_file_fetch_skip_mismatch_manual_and_optional(tmp_path):
    good_bytes = b"hello antarctica"
    good_sha = hashlib.sha256(good_bytes).hexdigest()
    manual_bytes = b"manual content\r\n"
    manual_sha = hashlib.sha256(manual_bytes).hexdigest()
    opt_bytes = b"optional video"
    opt_sha = hashlib.sha256(opt_bytes).hexdigest()
    bad_remote_sha = hashlib.sha256(b"expected").hexdigest()

    manifest = f.Manifest(
        files=(
            f.FileInput("sub/good.txt", "https://example.test/good", good_sha, True, "http", "doc"),
            f.FileInput("manual.rot", "https://example.test/manual", manual_sha, True, "manual", "doc", "manual hint"),
            f.FileInput("opt.mp4", "https://example.test/opt", opt_sha, False, "http", "doc"),
            f.FileInput("bad.bin", "https://example.test/bad", bad_remote_sha, True, "http", "doc"),
        ),
        mgds_archives=(),
        bundles=(),
    )

    calls: list[str] = []

    def fake_download(url: str, dest: Path, data: bytes | None, headers: dict[str, str] | None) -> str:
        calls.append(url)
        if url.endswith("/good"):
            dest.write_bytes(good_bytes)
            return good_sha
        if url.endswith("/opt"):
            raise f.DownloadError("HTTP 503 Service Unavailable")
        if url.endswith("/bad"):
            payload = b"wrong bytes"
            dest.write_bytes(payload)
            return hashlib.sha256(payload).hexdigest()
        raise AssertionError(f"unexpected URL {url}")

    raw_dir = tmp_path / "raw"
    results = f.fetch_all(manifest, raw_dir=raw_dir, downloader=fake_download, workers=2)
    by_label = {r.label: r for r in results}

    assert by_label["data/raw/sub/good.txt"].status == "fetched"
    assert (raw_dir / "sub/good.txt").read_bytes() == good_bytes
    assert by_label["data/raw/manual.rot"].status == "manual"
    assert "https://example.test/manual" in by_label["data/raw/manual.rot"].detail
    assert "manual hint" in by_label["data/raw/manual.rot"].detail
    assert by_label["data/raw/opt.mp4"].status == "failed"
    assert by_label["data/raw/bad.bin"].status == "mismatched"
    assert not (raw_dir / "bad.bin").exists()
    assert "https://example.test/manual" not in calls
    assert f.has_required_failures(results) is True

    (raw_dir / "manual.rot").write_bytes(manual_bytes)
    (raw_dir / "bad.bin").write_bytes(b"expected")
    calls.clear()
    results2 = f.fetch_all(manifest, raw_dir=raw_dir, skip_optional=True, downloader=fake_download, workers=2)
    by_label2 = {r.label: r for r in results2}
    assert calls == []
    assert by_label2["data/raw/sub/good.txt"].status == "already_present"
    assert by_label2["data/raw/manual.rot"].status == "already_present"
    assert by_label2["data/raw/bad.bin"].status == "already_present"
    assert by_label2["data/raw/opt.mp4"].status == "skipped"
    assert f.has_required_failures(results2) is False

    (raw_dir / "manual.rot").write_bytes(b"corrupted")
    results3 = f.fetch_all(manifest, raw_dir=raw_dir, verify_only=True, downloader=fake_download, workers=2)
    assert {r.label: r.status for r in results3}["data/raw/manual.rot"] == "mismatched"
    assert calls == []
    assert f.has_required_failures(results3) is True


def test_optional_failure_does_not_fail_exit_status(tmp_path):
    req_bytes = b"required"
    req_sha = hashlib.sha256(req_bytes).hexdigest()
    opt_sha = hashlib.sha256(b"optional").hexdigest()
    manifest = f.Manifest(
        files=(
            f.FileInput("req.txt", "https://example.test/req", req_sha, True, "http", "doc"),
            f.FileInput("opt.mp4", "https://example.test/opt", opt_sha, False, "http", "doc"),
        ),
        mgds_archives=(),
        bundles=(),
    )

    def fake_download(url: str, dest: Path, data: bytes | None, headers: dict[str, str] | None) -> str:
        if url.endswith("/req"):
            dest.write_bytes(req_bytes)
            return req_sha
        raise f.DownloadError("HTTP 404 Not Found")

    results = f.fetch_all(manifest, raw_dir=tmp_path / "raw", downloader=fake_download, workers=2)
    assert f.has_required_failures(results) is False
    summary = f.format_summary(results)
    assert "required OK: 1/1; optional OK: 0/1" in summary
    assert "[optional] data/raw/opt.mp4" in summary


def test_mgds_extract_selective_and_atlantic_consent_prompt(tmp_path):
    demets_plain = b"1 MagRev AN 1 -50 30 5 SRC 0 5n.1\n"
    demets_sha = hashlib.sha256(demets_plain).hexdigest()
    demets_tar = _make_tar_bytes(
        {
            "MGDS_Download/PlateReconstructions_DeMets/Nb_An_Data_2021.txt.gz": gzip.compress(demets_plain),
            "MGDS_Download/README.txt": b"unpinned readme",
            "demets-2021-hal.pdf": b"MALICIOUS OVERWRITE",
        }
    )

    atl_plain = b"1 MagRev EU 1 40 -30 5 SRC 0 1n\n"
    atl_sha = hashlib.sha256(atl_plain).hexdigest()
    atl_tar = _make_tar_bytes(
        {
            "MGDS_Download/PlateReconstructions_DeMets/Eu_Na_Data.txt.gz": gzip.compress(atl_plain),
            "MGDS_Download/README.txt": b"mgds readme",
        }
    )

    atl_urls = (
        "https://www.marine-geo.org/tools/datasets/29892",
        "https://www.marine-geo.org/tools/datasets/29893",
        "https://www.marine-geo.org/tools/datasets/29894",
    )
    manifest = f.Manifest(
        files=(),
        mgds_archives=(
            f.MgdsArchive(
                id="demets",
                mode="extract",
                target="demets",
                endpoint="https://api.marine-geo.org/services/download/download_accept.php",
                data_uids="2414476",
                terms_url="https://www.marine-geo.org/about/terms_of_use.php",
                dataset_urls=("https://www.marine-geo.org/tools/datasets/30177",),
                required=True,
                source_doc="data/SOURCES.md",
                members=(f.MgdsMember("MGDS_Download/PlateReconstructions_DeMets/Nb_An_Data_2021.txt.gz", demets_sha),),
            ),
            f.MgdsArchive(
                id="atlantic",
                mode="tar",
                target="atlantic.tar",
                endpoint="https://api.marine-geo.org/services/download/download_accept.php",
                data_uids="1782991,1782992,1782993",
                terms_url="https://www.marine-geo.org/about/terms_of_use.php",
                dataset_urls=atl_urls,
                required=True,
                source_doc="data/SOURCES.md",
                members=(f.MgdsMember("Eu_Na_Data.txt.gz", atl_sha),),
            ),
        ),
        bundles=(),
    )

    posts: list[bytes] = []

    def fake_download(url: str, dest: Path, data: bytes | None, headers: dict[str, str] | None) -> str:
        assert data is not None and b"purpose=Research" in data
        posts.append(data)
        payload = demets_tar if b"2414476" in data else atl_tar
        dest.write_bytes(payload)
        return hashlib.sha256(payload).hexdigest()

    raw_dir = tmp_path / "raw"
    (raw_dir / "demets").mkdir(parents=True)
    sibling = raw_dir / "demets" / "demets-2021-hal.pdf"
    sibling.write_bytes(b"%PDF-1.4 verified sibling")

    # Without --accept-mgds-terms: zero network, both reported manual, all 3 Atlantic dataset URLs listed.
    res_no_opt = f.fetch_all(manifest, raw_dir=raw_dir, accept_mgds_terms=False, downloader=fake_download, workers=2)
    assert posts == []
    assert all(r.status == "manual" for r in res_no_opt)
    assert f.has_required_failures(res_no_opt) is True
    atl_detail = next(r.detail for r in res_no_opt if r.label == "data/raw/atlantic.tar")
    for url in atl_urls:
        assert url in atl_detail

    # With --accept-mgds-terms: extracts ONLY expected member, ignores conflicting sibling and README.txt.
    res_opt = f.fetch_all(manifest, raw_dir=raw_dir, accept_mgds_terms=True, downloader=fake_download, workers=2)
    assert len(posts) == 2
    assert all(r.status == "fetched" for r in res_opt)
    assert sibling.read_bytes() == b"%PDF-1.4 verified sibling"
    assert not (raw_dir / "demets" / "MGDS_Download" / "README.txt").exists()
    assert (raw_dir / "demets" / "MGDS_Download" / "PlateReconstructions_DeMets" / "Nb_An_Data_2021.txt.gz").is_file()
    assert (raw_dir / "atlantic.tar").is_file()
    assert f.has_required_failures(res_opt) is False

    # Re-run without --accept-mgds-terms: already present, zero network.
    posts.clear()
    res_cached = f.fetch_all(manifest, raw_dir=raw_dir, accept_mgds_terms=False, downloader=fake_download, workers=2)
    assert posts == []
    assert all(r.status == "already_present" for r in res_cached)


def test_atlantic_tar_rejects_extra_gz_duplicates_and_links(tmp_path):
    plain = b"1 MagRev EU 1 40 -30 5 SRC 0 1n\n"
    sha = hashlib.sha256(plain).hexdigest()
    gz = gzip.compress(plain)
    member = (f.MgdsMember("Eu_Na_Data.txt.gz", sha),)

    bad_tars = {
        "extra_gz": _make_tar_bytes(
            {
                "MGDS_Download/Eu_Na_Data.txt.gz": gz,
                "MGDS_Download/Extra_Data.txt.gz": gz,
            }
        ),
        "duplicate_gz_basename": _make_tar_bytes(
            {
                "dir1/Eu_Na_Data.txt.gz": gz,
                "dir2/Eu_Na_Data.txt.gz": gz,
            }
        ),
        "duplicate_path": _make_tar_bytes(
            [
                ("MGDS_Download/Eu_Na_Data.txt.gz", gz, tarfile.REGTYPE, ""),
                ("MGDS_Download/README.txt", b"a", tarfile.REGTYPE, ""),
                ("./MGDS_Download/README.txt", b"b", tarfile.REGTYPE, ""),
            ]
        ),
        "symlink": _make_tar_bytes(
            [
                ("MGDS_Download/Eu_Na_Data.txt.gz", gz, tarfile.REGTYPE, ""),
                ("MGDS_Download/link.txt", b"", tarfile.SYMTYPE, "/etc/passwd"),
            ]
        ),
        "hardlink": _make_tar_bytes(
            [
                ("MGDS_Download/Eu_Na_Data.txt.gz", gz, tarfile.REGTYPE, ""),
                ("MGDS_Download/hard.txt", b"", tarfile.LNKTYPE, "MGDS_Download/Eu_Na_Data.txt.gz"),
            ]
        ),
    }

    for case, payload in bad_tars.items():
        tar_path = tmp_path / f"{case}.tar"
        tar_path.write_bytes(payload)
        errors = f._verify_tar_archive(tar_path, member)
        assert errors, f"Expected error for {case}"


def test_corruption_and_filesystem_errors_handled_per_item(tmp_path):
    good_bytes = b"valid sibling"
    good_sha = hashlib.sha256(good_bytes).hexdigest()
    dummy_sha = hashlib.sha256(b"x").hexdigest()

    manifest = f.Manifest(
        files=(
            f.FileInput("good.txt", "https://example.test/good", good_sha, True, "http", "doc"),
            f.FileInput("is_a_dir.txt", "https://example.test/dir", good_sha, True, "http", "doc"),
        ),
        mgds_archives=(
            f.MgdsArchive(
                id="demets",
                mode="extract",
                target="demets",
                endpoint="https://api.marine-geo.org/dl",
                data_uids="1",
                terms_url="https://www.marine-geo.org/terms",
                dataset_urls=("https://www.marine-geo.org/tools/datasets/30177",),
                required=True,
                source_doc="data/SOURCES.md",
                members=(f.MgdsMember("bad.txt.gz", dummy_sha),),
            ),
            f.MgdsArchive(
                id="atlantic",
                mode="tar",
                target="atlantic.tar",
                endpoint="https://api.marine-geo.org/dl",
                data_uids="2",
                terms_url="https://www.marine-geo.org/terms",
                dataset_urls=("https://www.marine-geo.org/tools/datasets/29892",),
                required=True,
                source_doc="data/SOURCES.md",
                members=(f.MgdsMember("Eu_Na_Data.txt.gz", dummy_sha),),
            ),
        ),
        bundles=(),
    )

    raw_dir = tmp_path / "raw"
    raw_dir.mkdir()
    (raw_dir / "good.txt").write_bytes(good_bytes)
    (raw_dir / "is_a_dir.txt").mkdir()
    (raw_dir / "demets").mkdir()
    (raw_dir / "demets" / "bad.txt.gz").write_bytes(_corrupt_gzip_bytes())
    (raw_dir / "atlantic.tar").write_bytes(_make_tar_bytes({"Eu_Na_Data.txt.gz": _corrupt_gzip_bytes()}))

    results = f.fetch_all(manifest, raw_dir=raw_dir, verify_only=True, workers=2)
    by_label = {r.label: r for r in results}
    assert by_label["data/raw/good.txt"].status == "already_present"
    assert by_label["data/raw/is_a_dir.txt"].status == "failed"
    assert by_label["data/raw/demets/"].status == "mismatched"
    assert by_label["data/raw/atlantic.tar"].status == "mismatched"


def test_symlinks_rejected_for_files_components_and_bundles(tmp_path):
    content = b"real data"
    sha = hashlib.sha256(content).hexdigest()
    bundle_sha = hashlib.sha256(hashlib.sha256(content).digest()).hexdigest()

    outside = tmp_path / "outside.txt"
    outside.write_bytes(content)
    outside_dir = tmp_path / "outside_dir"
    outside_dir.mkdir()
    (outside_dir / "nested.txt").write_bytes(content)

    raw_dir = tmp_path / "raw"
    raw_dir.mkdir()
    os.symlink(outside, raw_dir / "sym_file.txt")
    os.symlink(outside_dir, raw_dir / "sym_parent")
    (raw_dir / "bundle").mkdir()
    os.symlink(outside, raw_dir / "bundle" / "a.gmt")

    manifest = f.Manifest(
        files=(
            f.FileInput("sym_file.txt", "https://example.test/f", sha, True, "http", "doc"),
            f.FileInput("sym_parent/nested.txt", "https://example.test/n", sha, True, "http", "doc"),
        ),
        mgds_archives=(),
        bundles=(
            f.BundleInput(
                id="b",
                directory="bundle",
                sha256=bundle_sha,
                required=True,
                source_doc="doc",
                items=(f.BundleItem("a.gmt", "https://example.test/a.gmt"),),
            ),
        ),
    )

    res_verify = f.fetch_all(manifest, raw_dir=raw_dir, verify_only=True, workers=2)
    assert all(r.status == "failed" for r in res_verify)
    assert all("symlink" in r.detail.lower() for r in res_verify)

    def never_called(*_args):
        raise AssertionError("downloader should not run on symlink targets")

    res_fetch = f.fetch_all(manifest, raw_dir=raw_dir, downloader=never_called, workers=2)
    assert all(r.status == "failed" for r in res_fetch)
    assert outside.read_bytes() == content


def test_bundle_fetch_skip_repair_and_extra_file_detection(tmp_path):
    a_bytes = b"file a"
    b_bytes = b"file b"
    expected_combined = hashlib.sha256(
        hashlib.sha256(a_bytes).digest() + hashlib.sha256(b_bytes).digest()
    ).hexdigest()

    manifest = f.Manifest(
        files=(),
        mgds_archives=(),
        bundles=(
            f.BundleInput(
                id="cessation",
                directory="cessation",
                sha256=expected_combined,
                required=True,
                source_doc="docs/research/cessation.md",
                items=(
                    f.BundleItem("a.gmt", "https://example.test/a.gmt"),
                    f.BundleItem("b.gmt", "https://example.test/b.gmt"),
                ),
            ),
        ),
    )

    calls: list[str] = []

    def fake_download(url: str, dest: Path, data: bytes | None, headers: dict[str, str] | None) -> str:
        calls.append(url)
        payload = a_bytes if url.endswith("a.gmt") else b_bytes
        dest.write_bytes(payload)
        return hashlib.sha256(payload).hexdigest()

    raw_dir = tmp_path / "raw"
    # Run with workers=1 to verify single shared executor never deadlocks.
    res1 = f.fetch_all(manifest, raw_dir=raw_dir, downloader=fake_download, workers=1)
    assert res1[0].status == "fetched"
    assert sorted(calls) == ["https://example.test/a.gmt", "https://example.test/b.gmt"]

    calls.clear()
    res2 = f.fetch_all(manifest, raw_dir=raw_dir, downloader=fake_download, workers=1)
    assert res2[0].status == "already_present"
    assert calls == []

    (raw_dir / "cessation" / "a.gmt").write_bytes(b"stale")
    (raw_dir / "cessation" / "b.gmt").unlink()
    calls.clear()
    res3 = f.fetch_all(manifest, raw_dir=raw_dir, downloader=fake_download, workers=2)
    assert res3[0].status == "fetched"
    assert (raw_dir / "cessation" / "a.gmt").read_bytes() == a_bytes
    assert (raw_dir / "cessation" / "b.gmt").read_bytes() == b_bytes

    stray = raw_dir / "cessation" / "stray.txt"
    stray.write_bytes(b"oops")
    res4 = f.fetch_all(manifest, raw_dir=raw_dir, downloader=fake_download, workers=2)
    assert res4[0].status == "mismatched"
    assert "stray.txt" in res4[0].detail
    assert stray.exists()
