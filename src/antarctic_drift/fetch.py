"""Fetch and SHA-256-verify pinned external inputs into data/raw/.

Manifest definitions live in data/inputs.toml and are cross-checked against
data/SOURCES.md, docs/research/eligibility.md, and docs/research/cessation.md
by tests/test_fetch.py.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import http.client
import os
import re
import shutil
import ssl
import subprocess
import sys
import tarfile
import tempfile
import threading
import time
import tomllib
import urllib.error
import urllib.parse
import urllib.request
import zlib
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path, PurePosixPath
from typing import BinaryIO, Callable, Literal

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_RAW_DIR = ROOT / "data" / "raw"
DEFAULT_MANIFEST = ROOT / "data" / "inputs.toml"

CHUNK_SIZE = 65536
DEFAULT_WORKERS = 6
MAX_PER_HOST = 3
REQUEST_TIMEOUT_SECONDS = 60
MAX_RETRIES = 2
RETRYABLE_HTTP_CODES = frozenset({429, 500, 502, 503, 504})
USER_AGENT = "antarctic-drift-fetch/0.1 (Python urllib)"
HEX64_RE = re.compile(r"^[0-9a-f]{64}$")
GZIP_ERRORS = (EOFError, OSError, gzip.BadGzipFile, zlib.error)

Status = Literal["fetched", "already_present", "manual", "mismatched", "failed", "skipped"]
DownloadFn = Callable[[str, Path, bytes | None, dict[str, str] | None], str]


@dataclass(frozen=True)
class FileInput:
    path: str
    url: str
    sha256: str
    required: bool
    retrieval: Literal["http", "manual"]
    source_doc: str
    note: str = ""


@dataclass(frozen=True)
class MgdsMember:
    path: str
    sha256: str


@dataclass(frozen=True)
class MgdsArchive:
    id: str
    mode: Literal["extract", "tar"]
    target: str
    endpoint: str
    data_uids: str
    terms_url: str
    dataset_urls: tuple[str, ...]
    required: bool
    source_doc: str
    members: tuple[MgdsMember, ...]


@dataclass(frozen=True)
class BundleItem:
    filename: str
    url: str


@dataclass(frozen=True)
class BundleInput:
    id: str
    directory: str
    sha256: str
    required: bool
    source_doc: str
    items: tuple[BundleItem, ...]


@dataclass(frozen=True)
class Manifest:
    files: tuple[FileInput, ...]
    mgds_archives: tuple[MgdsArchive, ...]
    bundles: tuple[BundleInput, ...]


@dataclass(frozen=True)
class ItemResult:
    label: str
    required: bool
    status: Status
    detail: str


class DownloadError(Exception):
    """Raised when an HTTP transfer cannot complete."""


class _RedirectProtocolError(urllib.error.URLError):
    """Non-retryable error raised when a redirect leaves HTTPS."""


def _req(mapping: dict[str, object], key: str, kind: type, ctx: str):
    val = mapping.get(key)
    if not isinstance(val, kind) or (kind is str and not val):
        raise ValueError(f"Field {key!r} in {ctx} must be a valid {kind.__name__}")
    return val


def _check_sha256(digest: str, ctx: str) -> str:
    if not HEX64_RE.fullmatch(digest):
        raise ValueError(f"Invalid SHA-256 digest {digest!r} in {ctx}")
    return digest


def _check_https(url: str, ctx: str) -> str:
    p = urllib.parse.urlsplit(url)
    if p.scheme != "https" or not p.netloc:
        raise ValueError(f"Invalid HTTPS URL {url!r} in {ctx}")
    return url


def _check_relpath(relpath: str, ctx: str, *, allow_dot: bool = False) -> str:
    if not relpath or relpath.startswith("/") or "\\" in relpath:
        raise ValueError(f"Unsafe relative path {relpath!r} in {ctx}")
    posix = PurePosixPath(relpath)
    if posix.is_absolute() or ".." in posix.parts or (not allow_dot and not posix.parts):
        raise ValueError(f"Unsafe relative path {relpath!r} in {ctx}")
    return posix.as_posix()


def load_manifest(path: Path = DEFAULT_MANIFEST) -> Manifest:
    """Load and strictly validate data/inputs.toml."""
    raw = tomllib.loads(path.read_text(encoding="utf-8"))
    for section in ("files", "mgds_archives", "bundles"):
        if not isinstance(raw.get(section), list):
            raise ValueError(f"Manifest {path} must define list table [[{section}]]")

    seen_paths, seen_ids = set(), set()

    def claim(bucket: set[str], value: str, kind: str, ctx: str) -> str:
        if value in bucket:
            raise ValueError(f"Duplicate {kind} {value!r} in {ctx}")
        bucket.add(value)
        return value

    files = []
    for i, e in enumerate(raw["files"]):
        ctx = f"files[{i}]"
        if (ret := _req(e, "retrieval", str, ctx)) not in ("http", "manual"):
            raise ValueError(f"Unsupported retrieval {ret!r} in {ctx}")
        files.append(FileInput(
            claim(seen_paths, _check_relpath(_req(e, "path", str, ctx), ctx), "target path", ctx),
            _check_https(_req(e, "url", str, ctx), ctx), _check_sha256(_req(e, "sha256", str, ctx), ctx),
            _req(e, "required", bool, ctx), ret, _req(e, "source_doc", str, ctx),
            _req(e, "note", str, ctx) if "note" in e else "",
        ))

    mgds = []
    for i, e in enumerate(raw["mgds_archives"]):
        ctx = f"mgds_archives[{i}]"
        aid = claim(seen_ids, _req(e, "id", str, ctx), "id", ctx)
        if (mode := _req(e, "mode", str, ctx)) not in ("extract", "tar"):
            raise ValueError(f"Unsupported MGDS mode {mode!r} in {ctx}")
        target = _check_relpath(_req(e, "target", str, ctx), ctx)
        if mode == "tar":
            claim(seen_paths, target, "target path", ctx)
        urls = _req(e, "dataset_urls", list, ctx)
        if not urls or not all(isinstance(u, str) for u in urls):
            raise ValueError(f"Field 'dataset_urls' in {ctx} must be a non-empty list of strings")
        raw_members = _req(e, "members", list, ctx)
        if not raw_members:
            raise ValueError(f"Archive {ctx} must list at least one member")
        members, seen_m = [], set()
        for j, m in enumerate(raw_members):
            mctx = f"{ctx}.members[{j}]"
            mpath = _check_relpath(_req(m, "path", str, mctx), mctx)
            claim(seen_m, PurePosixPath(mpath).name if mode == "tar" else mpath, "member", mctx)
            if mode == "extract":
                claim(seen_paths, (PurePosixPath(target) / mpath).as_posix(), "target path", mctx)
            members.append(MgdsMember(mpath, _check_sha256(_req(m, "sha256", str, mctx), mctx)))
        mgds.append(MgdsArchive(
            aid, mode, target, _check_https(_req(e, "endpoint", str, ctx), ctx),
            _req(e, "data_uids", str, ctx), _check_https(_req(e, "terms_url", str, ctx), ctx),
            tuple(_check_https(u, f"{ctx}.dataset_urls") for u in urls),
            _req(e, "required", bool, ctx), _req(e, "source_doc", str, ctx), tuple(members),
        ))

    bundles = []
    for i, e in enumerate(raw["bundles"]):
        ctx = f"bundles[{i}]"
        bid = claim(seen_ids, _req(e, "id", str, ctx), "id", ctx)
        directory = _check_relpath(_req(e, "directory", str, ctx), ctx)
        raw_items = _req(e, "items", list, ctx)
        if not raw_items:
            raise ValueError(f"Bundle {ctx} must list at least one item")
        items = []
        for j, it in enumerate(raw_items):
            ictx = f"{ctx}.items[{j}]"
            fname = _req(it, "filename", str, ictx)
            if "/" in fname or "\\" in fname or fname in (".", ".."):
                raise ValueError(f"Invalid filename {fname!r} in {ictx}")
            claim(seen_paths, (PurePosixPath(directory) / fname).as_posix(), "target path", ictx)
            items.append(BundleItem(fname, _check_https(_req(it, "url", str, ictx), ictx)))
        bundles.append(BundleInput(
            bid, directory, _check_sha256(_req(e, "sha256", str, ctx), ctx),
            _req(e, "required", bool, ctx), _req(e, "source_doc", str, ctx), tuple(items),
        ))

    dir_prefixes = {p.as_posix() for rel in seen_paths for p in PurePosixPath(rel).parents if p.parts}
    dir_prefixes |= {b.directory for b in bundles} | {a.target for a in mgds if a.mode == "extract"}
    if collisions := seen_paths & dir_prefixes:
        raise ValueError(f"Manifest path collides with directory prefix: {sorted(collisions)[0]!r}")
    return Manifest(tuple(files), tuple(mgds), tuple(bundles))


def resolve_under(base: Path, relpath: str) -> Path:
    """Resolve a validated relative path inside base without traversing or targeting symlinks."""
    norm = _check_relpath(relpath, "path")
    if base.is_symlink():
        raise ValueError(f"Base directory must not be a symlink: {base}")
    current = base.resolve()
    for part in PurePosixPath(norm).parts:
        current = current / part
        if current.is_symlink():
            raise ValueError(f"Symlink not allowed in target path: {relpath!r}")
    return current


def _sha256_stream(fh: BinaryIO) -> bytes:
    h = hashlib.sha256()
    while chunk := fh.read(CHUNK_SIZE):
        h.update(chunk)
    return h.digest()


def sha256_file(path: Path) -> str:
    with path.open("rb") as fh:
        return _sha256_stream(fh).hex()


def _check_gzip_stream(raw_stream: BinaryIO, expected_sha: str, name: str) -> str | None:
    try:
        with gzip.GzipFile(fileobj=raw_stream, mode="rb") as gz:
            actual = _sha256_stream(gz).hex()
    except GZIP_ERRORS as exc:
        return f"{name}: gzip decompression failed ({exc})"
    return None if actual == expected_sha else f"{name}: SHA-256 {actual}, expected {expected_sha}"


def combined_sha256(paths: list[Path]) -> str:
    """Combined digest matching docs/research/cessation.md (sorted by filename)."""
    digests = []
    for p in sorted(paths, key=lambda p: p.name):
        with p.open("rb") as fh:
            digests.append(_sha256_stream(fh))
    return hashlib.sha256(b"".join(digests)).hexdigest()


def _build_ssl_context() -> ssl.SSLContext:
    """Build a TLS context, loading exported macOS system root PEMs on Darwin.

    Loads raw roots from SystemRootCertificates.keychain because uv's bundled
    Python omits CAs needed by some hosts; this is not equivalent to native macOS
    trust-settings evaluation.
    """
    ctx = ssl.create_default_context()
    if sys.platform == "darwin":
        keychain = "/System/Library/Keychains/SystemRootCertificates.keychain"
        pems = subprocess.check_output(["/usr/bin/security", "find-certificate", "-a", "-p", keychain], text=True)
        ctx.load_verify_locations(cadata=pems)
    return ctx


class _HttpsOnlyRedirectHandler(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        resolved = urllib.parse.urljoin(req.full_url, newurl)
        p = urllib.parse.urlsplit(resolved)
        if p.scheme != "https" or not p.netloc:
            raise _RedirectProtocolError(f"Refusing non-HTTPS redirect to {resolved!r}")
        return super().redirect_request(req, fp, code, msg, headers, resolved)


class HttpDownloader:
    """Streaming HTTPS-only urllib downloader with per-host cap and retries."""

    def __init__(self, timeout: int = REQUEST_TIMEOUT_SECONDS, max_retries: int = MAX_RETRIES, max_per_host: int = MAX_PER_HOST):
        if max_per_host < 1:
            raise ValueError("max_per_host must be >= 1")
        self._timeout, self._max_retries, self._max_per_host = timeout, max_retries, max_per_host
        self._lock, self._host_sems = threading.Lock(), {}
        self._opener = urllib.request.build_opener(
            urllib.request.HTTPSHandler(context=_build_ssl_context()), _HttpsOnlyRedirectHandler()
        )

    def __call__(self, url: str, dest: Path, data: bytes | None = None, headers: dict[str, str] | None = None) -> str:
        _check_https(url, "download")
        req_headers = {"User-Agent": USER_AGENT}
        if headers is not None:
            req_headers.update(headers)
        with self._lock:
            sem = self._host_sems.setdefault(urllib.parse.urlsplit(url).netloc.lower(), threading.Semaphore(self._max_per_host))

        for attempt in range(self._max_retries + 1):
            request = urllib.request.Request(url, data=data, headers=req_headers)
            try:
                with sem, self._opener.open(request, timeout=self._timeout) as resp:
                    if urllib.parse.urlsplit(resp.geturl()).scheme != "https":
                        raise DownloadError(f"Refusing non-HTTPS response URL {resp.geturl()!r}")
                    h = hashlib.sha256()
                    with dest.open("wb") as out:
                        while chunk := resp.read(CHUNK_SIZE):
                            out.write(chunk)
                            h.update(chunk)
                    return h.hexdigest()
            except urllib.error.HTTPError as exc:
                if exc.code not in RETRYABLE_HTTP_CODES or attempt == self._max_retries:
                    raise DownloadError(f"HTTP {exc.code} {exc.reason}") from exc
                delay = 1.5 * (2**attempt)
                if exc.headers is not None and "Retry-After" in exc.headers:
                    try:
                        delay = max(1.0, min(30.0, float(exc.headers["Retry-After"])))
                    except ValueError:
                        pass
                time.sleep(delay)
            except _RedirectProtocolError as exc:
                raise DownloadError(str(exc)) from exc
            except (urllib.error.URLError, TimeoutError, http.client.HTTPException, OSError) as exc:
                if (isinstance(exc, urllib.error.URLError) and isinstance(exc.reason, ssl.SSLError)) or attempt == self._max_retries:
                    raise DownloadError(str(exc)) from exc
                time.sleep(1.5 * (2**attempt))
        raise AssertionError("unreachable")


def _mkstemp(staging_root: Path, prefix: str, suffix: str = "") -> Path:
    fd, name = tempfile.mkstemp(prefix=prefix, suffix=suffix, dir=staging_root)
    os.close(fd)
    return Path(name)


def _verify_tar_archive(tar_path: Path, members: tuple[MgdsMember, ...]) -> list[str]:
    """Verify a kept MGDS tar: exact .gz member set, no links, no duplicates."""
    errors, expected = [], {m.path: m.sha256 for m in members}
    try:
        with tarfile.open(tar_path, "r:") as tar:
            seen_paths, gz_by_name = set(), {}
            for tm in tar.getmembers():
                norm = _check_relpath(tm.name, "tar", allow_dot=True)
                if tm.issym() or tm.islnk():
                    errors.append(f"{tm.name}: links are not allowed in tar archive")
                elif not (tm.isfile() or tm.isdir()):
                    errors.append(f"{tm.name}: unsupported tar member type")
                elif norm in seen_paths:
                    errors.append(f"{tm.name}: duplicate tar member")
                else:
                    seen_paths.add(norm)
                    if tm.name.lower().endswith(".gz"):
                        base = PurePosixPath(norm).name
                        if not tm.isfile():
                            errors.append(f"{tm.name}: .gz member is not a regular file")
                        elif base in gz_by_name:
                            errors.append(f"{base}: duplicate gzip member in tar archive")
                        else:
                            gz_by_name[base] = tm
            if extra := sorted(set(gz_by_name) - set(expected)):
                errors.append(f"unexpected gzip member(s): {', '.join(extra)}")
            if missing := sorted(set(expected) - set(gz_by_name)):
                errors.append(f"missing gzip member(s): {', '.join(missing)}")
            for name, expected_sha in expected.items():
                if (tm := gz_by_name.get(name)) is None:
                    continue
                if (extracted := tar.extractfile(tm)) is None:
                    errors.append(f"{name}: unable to read member from tar")
                    continue
                with extracted:
                    if err := _check_gzip_stream(extracted, expected_sha, name):
                        errors.append(err)
    except (tarfile.TarError, OSError, ValueError) as exc:
        return [f"invalid tar archive ({exc})"]
    return errors


def _stage_extract_members(
    tar_path: Path, members: tuple[MgdsMember, ...], staging_root: Path
) -> tuple[list[tuple[MgdsMember, Path]], list[str]]:
    """Extract only expected regular tar members via extractfile() and stream-verify gzip SHA-256."""
    staged, errors = [], []
    matches: dict[str, list[tarfile.TarInfo]] = {m.path: [] for m in members}
    try:
        with tarfile.open(tar_path, "r:") as tar:
            for tm in tar.getmembers():
                try:
                    norm = _check_relpath(tm.name, "tar", allow_dot=True)
                except ValueError:
                    continue
                if norm in matches:
                    matches[norm].append(tm)
            for m in members:
                found = matches[m.path]
                if len(found) != 1 or not found[0].isfile():
                    errors.append(f"{m.path}: expected 1 regular tar member, found {len(found)}")
                elif (extracted := tar.extractfile(found[0])) is None:
                    errors.append(f"{m.path}: unable to read member from tar")
                else:
                    tmp_file = _mkstemp(staging_root, "mgds-member-")
                    staged.append((m, tmp_file))
                    with extracted, tmp_file.open("wb") as out:
                        shutil.copyfileobj(extracted, out, CHUNK_SIZE)
                    with tmp_file.open("rb") as fh:
                        if err := _check_gzip_stream(fh, m.sha256, m.path):
                            errors.append(err)
    except (tarfile.TarError, OSError) as exc:
        errors.append(f"invalid tar archive ({exc})")
    return staged, errors


def _process_file(
    entry: FileInput, raw_dir: Path, staging_root: Path | None, downloader: DownloadFn,
    *, verify_only: bool, skip_optional: bool,
) -> ItemResult:
    label = f"data/raw/{entry.path}"
    target = resolve_under(raw_dir, entry.path)
    if target.exists() and not target.is_file():
        return ItemResult(label, entry.required, "failed", "target exists and is not a regular file")
    if target.is_file():
        if (actual := sha256_file(target)) == entry.sha256:
            return ItemResult(label, entry.required, "already_present", f"SHA-256 {actual[:12]}")
        if entry.retrieval == "manual" or verify_only or (not entry.required and skip_optional):
            return ItemResult(label, entry.required, "mismatched", f"SHA-256 {actual}, expected {entry.sha256} (source: {entry.url})")
    elif not entry.required and skip_optional:
        return ItemResult(label, entry.required, "skipped", "optional input skipped (--skip-optional)")
    elif entry.retrieval == "manual":
        suffix = f" ({entry.note})" if entry.note else ""
        return ItemResult(label, entry.required, "manual", f"download {entry.url} -> {label}{suffix}")
    elif verify_only:
        return ItemResult(label, entry.required, "failed", f"missing (source: {entry.url})")

    assert staging_root is not None
    tmp_path = _mkstemp(staging_root, "file-")
    try:
        if (actual := downloader(entry.url, tmp_path, None, None)) != entry.sha256:
            return ItemResult(label, entry.required, "mismatched", f"downloaded SHA-256 {actual}, expected {entry.sha256} (source: {entry.url})")
        target = resolve_under(raw_dir, entry.path)
        target.parent.mkdir(parents=True, exist_ok=True)
        os.replace(tmp_path, target)
        return ItemResult(label, entry.required, "fetched", f"SHA-256 {actual[:12]}")
    except DownloadError as exc:
        return ItemResult(label, entry.required, "failed", f"{exc} (source: {entry.url})")
    finally:
        tmp_path.unlink(missing_ok=True)


def _process_mgds_archive(
    archive: MgdsArchive, raw_dir: Path, staging_root: Path | None, downloader: DownloadFn,
    *, verify_only: bool, accept_mgds_terms: bool, skip_optional: bool,
) -> ItemResult:
    label = f"data/raw/{archive.target}" + ("/" if archive.mode == "extract" else "")
    datasets = ", ".join(archive.dataset_urls)
    present, errors = False, []
    if archive.mode == "tar":
        tar_path = resolve_under(raw_dir, archive.target)
        if tar_path.exists() and not tar_path.is_file():
            return ItemResult(label, archive.required, "failed", "target exists and is not a regular file")
        if tar_path.is_file():
            present, errors = True, _verify_tar_archive(tar_path, archive.members)
    else:
        member_paths = [(m, resolve_under(raw_dir, f"{archive.target}/{m.path}")) for m in archive.members]
        for _, p in member_paths:
            if p.exists() and not p.is_file():
                return ItemResult(label, archive.required, "failed", f"{p.name}: target is not a regular file")
        if all(p.is_file() for _, p in member_paths):
            present = True
            for m, p in member_paths:
                with p.open("rb") as fh:
                    if err := _check_gzip_stream(fh, m.sha256, m.path):
                        errors.append(err)

    if present:
        if not errors:
            kind = "tar gzip" if archive.mode == "tar" else "gzip"
            return ItemResult(label, archive.required, "already_present", f"{len(archive.members)} {kind} members verified")
        if verify_only or not accept_mgds_terms or (not archive.required and skip_optional):
            return ItemResult(label, archive.required, "mismatched", "; ".join(errors))
    if not archive.required and skip_optional:
        return ItemResult(label, archive.required, "skipped", "optional input skipped (--skip-optional)")
    if verify_only:
        return ItemResult(label, archive.required, "failed", f"missing (datasets: {datasets})")
    if not accept_mgds_terms:
        return ItemResult(
            label, archive.required, "manual",
            f"review MGDS terms at {archive.terms_url} and dataset(s) {datasets}, "
            f"then re-run with --accept-mgds-terms or download manually into {label}",
        )

    assert staging_root is not None
    tmp_tar, staged_members = _mkstemp(staging_root, f"mgds-{archive.id}-", ".tar"), []
    try:
        payload = urllib.parse.urlencode(
            {"purpose": "Research", "client": "DataLink", "force_download": "1", "data_uids": archive.data_uids}
        ).encode("ascii")
        downloader(archive.endpoint, tmp_tar, payload, {"Content-Type": "application/x-www-form-urlencoded"})
        if archive.mode == "tar":
            if errors := _verify_tar_archive(tmp_tar, archive.members):
                return ItemResult(label, archive.required, "mismatched", "; ".join(errors))
            tar_target = resolve_under(raw_dir, archive.target)
            tar_target.parent.mkdir(parents=True, exist_ok=True)
            os.replace(tmp_tar, tar_target)
            return ItemResult(label, archive.required, "fetched", f"{len(archive.members)} tar gzip members verified")

        staged_members, errors = _stage_extract_members(tmp_tar, archive.members, staging_root)
        if errors:
            return ItemResult(label, archive.required, "mismatched", "; ".join(errors))
        destinations = [resolve_under(raw_dir, f"{archive.target}/{m.path}") for m, _ in staged_members]
        for dst in destinations:
            if dst.exists() and not dst.is_file():
                return ItemResult(label, archive.required, "failed", f"{dst.name}: target is not a regular file")
        for (_, staged_path), dst in zip(staged_members, destinations):
            dst.parent.mkdir(parents=True, exist_ok=True)
            os.replace(staged_path, dst)
        return ItemResult(label, archive.required, "fetched", f"{len(archive.members)} gzip members extracted and verified")
    except DownloadError as exc:
        return ItemResult(label, archive.required, "failed", f"{exc} (endpoint: {archive.endpoint})")
    finally:
        tmp_tar.unlink(missing_ok=True)
        for _, staged_path in staged_members:
            staged_path.unlink(missing_ok=True)


def _process_bundle(
    bundle: BundleInput, raw_dir: Path, staging_root: Path | None, downloader: DownloadFn,
    pool: ThreadPoolExecutor, *, verify_only: bool, skip_optional: bool,
) -> ItemResult:
    """Verify or fetch a directory bundle on the caller thread, submitting downloads to pool."""
    label = f"data/raw/{bundle.directory}/ ({len(bundle.items)} files)"
    dest_dir = resolve_under(raw_dir, bundle.directory)
    if dest_dir.exists() and not dest_dir.is_dir():
        return ItemResult(label, bundle.required, "failed", "target directory path is not a directory")

    expected_names, existing, extra = {it.filename for it in bundle.items}, {}, []
    if dest_dir.is_dir():
        for child in sorted(dest_dir.iterdir(), key=lambda p: p.name):
            if child.is_symlink():
                return ItemResult(label, bundle.required, "failed", f"symlink not allowed in data/raw/{bundle.directory}/: {child.name}")
            if child.name in expected_names and child.is_file():
                existing[child.name] = child
            else:
                extra.append(child.name)
    if extra:
        return ItemResult(label, bundle.required, "mismatched", f"unexpected entries in data/raw/{bundle.directory}/: {', '.join(extra)}")

    missing = [it for it in bundle.items if it.filename not in existing]
    if not missing:
        if (actual := combined_sha256(list(existing.values()))) == bundle.sha256:
            return ItemResult(label, bundle.required, "already_present", f"combined SHA-256 {actual[:12]}")
        if verify_only or (not bundle.required and skip_optional):
            return ItemResult(label, bundle.required, "mismatched", f"combined SHA-256 {actual}, expected {bundle.sha256}")
    if not bundle.required and skip_optional:
        return ItemResult(label, bundle.required, "skipped", "optional input skipped (--skip-optional)")
    if verify_only:
        return ItemResult(label, bundle.required, "failed", f"missing {len(missing)} of {len(bundle.items)} files")

    assert staging_root is not None
    stage_dir = Path(tempfile.mkdtemp(prefix=f"bundle-{bundle.id}-", dir=staging_root))
    staged: dict[str, Path] = {}

    def fetch_items(items: list[BundleItem]) -> list[str]:
        futs = {pool.submit(downloader, it.url, stage_dir / it.filename, None, None): it for it in items}
        errs = []
        for fut in as_completed(futs):
            it = futs[fut]
            try:
                fut.result()
                staged[it.filename] = stage_dir / it.filename
            except (DownloadError, OSError, ValueError) as exc:
                errs.append(f"{it.filename}: {exc} ({it.url})")
        return errs

    if errors := fetch_items(missing if missing else list(bundle.items)):
        return ItemResult(label, bundle.required, "failed", "; ".join(sorted(errors)))
    actual = combined_sha256([staged[it.filename] if it.filename in staged else existing[it.filename] for it in bundle.items])
    if actual != bundle.sha256 and len(staged) < len(bundle.items):
        if errors := fetch_items([it for it in bundle.items if it.filename not in staged]):
            return ItemResult(label, bundle.required, "failed", "; ".join(sorted(errors)))
        actual = combined_sha256([staged[it.filename] for it in bundle.items])
    if actual != bundle.sha256:
        return ItemResult(label, bundle.required, "mismatched", f"combined SHA-256 {actual}, expected {bundle.sha256}")

    dest_dir = resolve_under(raw_dir, bundle.directory)
    targets = [(p, resolve_under(raw_dir, f"{bundle.directory}/{name}")) for name, p in sorted(staged.items())]
    dest_dir.mkdir(parents=True, exist_ok=True)
    for staged_path, dst in targets:
        os.replace(staged_path, dst)
    return ItemResult(label, bundle.required, "fetched", f"combined SHA-256 {actual[:12]}")


def _guard(label: str, required: bool, fn: Callable[..., ItemResult], *args, **kwargs) -> ItemResult:
    try:
        return fn(*args, **kwargs)
    except (OSError, tarfile.TarError, zlib.error, EOFError, DownloadError, ValueError) as exc:
        return ItemResult(label, required, "failed", str(exc))


def fetch_all(
    manifest: Manifest,
    raw_dir: Path = DEFAULT_RAW_DIR,
    *,
    verify_only: bool = False,
    accept_mgds_terms: bool = False,
    skip_optional: bool = False,
    workers: int = DEFAULT_WORKERS,
    downloader: DownloadFn | None = None,
) -> list[ItemResult]:
    """Verify and fetch every manifest entry into raw_dir using one worker pool."""
    if workers < 1:
        raise ValueError("workers must be >= 1")
    if verify_only:
        def _offline_guard(url: str, dest: Path, data: bytes | None, headers: dict[str, str] | None) -> str:
            raise AssertionError(f"Unexpected network call in verify_only mode: {url}")
        active_downloader, staging_root = _offline_guard, None
    else:
        if raw_dir.is_symlink():
            raise ValueError(f"Target raw_dir must not be a symlink: {raw_dir}")
        active_downloader = downloader if downloader is not None else HttpDownloader()
        raw_dir.mkdir(parents=True, exist_ok=True)
        staging_root = Path(tempfile.mkdtemp(prefix=".fetch-tmp-", dir=raw_dir))

    try:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futs = [
                pool.submit(_guard, f"data/raw/{e.path}", e.required, _process_file, e, raw_dir, staging_root, active_downloader, verify_only=verify_only, skip_optional=skip_optional)
                for e in manifest.files
            ] + [
                pool.submit(_guard, f"data/raw/{a.target}" + ("/" if a.mode == "extract" else ""), a.required, _process_mgds_archive, a, raw_dir, staging_root, active_downloader, verify_only=verify_only, accept_mgds_terms=accept_mgds_terms, skip_optional=skip_optional)
                for a in manifest.mgds_archives
            ]
            results = [fut.result() for fut in futs]
            for b in manifest.bundles:
                label = f"data/raw/{b.directory}/ ({len(b.items)} files)"
                results.append(_guard(label, b.required, _process_bundle, b, raw_dir, staging_root, active_downloader, pool, verify_only=verify_only, skip_optional=skip_optional))
            return results
    finally:
        if staging_root is not None and staging_root.exists():
            shutil.rmtree(staging_root, ignore_errors=True)


def has_required_failures(results: list[ItemResult]) -> bool:
    return any(r.required and r.status not in ("fetched", "already_present") for r in results)


def format_summary(results: list[ItemResult]) -> str:
    """Format a concise, grouped report of fetch/verification outcomes."""
    sections: tuple[tuple[str, Status], ...] = (
        ("Fetched", "fetched"), ("Already present", "already_present"),
        ("Needs manual retrieval", "manual"), ("Mismatched", "mismatched"),
        ("Failed", "failed"), ("Skipped optional", "skipped"),
    )
    buckets: dict[Status, list[ItemResult]] = {status: [] for _, status in sections}
    for r in results:
        buckets[r.status].append(r)
    req_ok = sum(1 for r in results if r.required and r.status in ("fetched", "already_present"))
    req_total = sum(1 for r in results if r.required)
    opt_ok = sum(1 for r in results if not r.required and r.status in ("fetched", "already_present"))
    lines = [
        f"Summary: {len(buckets['fetched'])} fetched, {len(buckets['already_present'])} already present, "
        f"{len(buckets['manual'])} manual, {len(buckets['mismatched'])} mismatched, "
        f"{len(buckets['failed'])} failed, {len(buckets['skipped'])} skipped "
        f"(required OK: {req_ok}/{req_total}; optional OK: {opt_ok}/{len(results) - req_total})"
    ]
    for title, status in sections:
        if buckets[status]:
            lines.append(f"\n{title} ({len(buckets[status])}):")
            lines.extend(f"  - [{'required' if it.required else 'optional'}] {it.label}: {it.detail}" for it in buckets[status])
    return "\n".join(lines)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="python -m antarctic_drift.fetch",
        description="Fetch and SHA-256-verify pinned external inputs listed in data/inputs.toml.",
        allow_abbrev=False,
    )
    parser.add_argument("--accept-mgds-terms", action="store_true", help="Confirm you have reviewed MGDS terms of use and authorize downloading MGDS archives with purpose=Research.")
    parser.add_argument("--verify-only", action="store_true", help="Verify existing files under data/raw/ without network requests.")
    parser.add_argument("--skip-optional", action="store_true", help="Skip optional inputs (supplementary MP4s).")
    parser.add_argument("--workers", type=int, default=DEFAULT_WORKERS, help=f"Maximum concurrent downloads (default: {DEFAULT_WORKERS}).")
    parser.add_argument("--raw-dir", type=Path, default=DEFAULT_RAW_DIR, help="Target directory for raw inputs (default: data/raw).")
    parser.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST, help="Path to inputs manifest TOML (default: data/inputs.toml).")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.workers < 1:
        raise SystemExit("--workers must be >= 1")
    results = fetch_all(
        load_manifest(args.manifest), raw_dir=args.raw_dir, verify_only=args.verify_only,
        accept_mgds_terms=args.accept_mgds_terms, skip_optional=args.skip_optional, workers=args.workers,
    )
    print(format_summary(results))
    return 1 if has_required_failures(results) else 0


if __name__ == "__main__":
    sys.exit(main())
