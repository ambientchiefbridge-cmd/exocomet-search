"""Verify repository guardrails: AGENTS.md presence, Python syntax, and binary size limits."""

from pathlib import Path
import py_compile
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
MAX_BYTES = 5_000_000
ALLOWLIST_PATH = ROOT / ".github" / "large-file-allowlist.txt"
LFS_PREFIX = b"version https://git-lfs.github.com/spec/v1"


def tracked_files():
    raw = subprocess.check_output(["git", "ls-files", "-z"], cwd=ROOT)
    return [p for p in raw.decode("utf-8").split("\x00") if p]


def load_allowlist():
    if not ALLOWLIST_PATH.exists():
        return set()
    entries = set()
    for line in ALLOWLIST_PATH.read_text(encoding="utf-8").splitlines():
        item = line.strip()
        if item and not item.startswith("#"):
            entries.add(item)
    return entries


def main():
    if not (ROOT / "AGENTS.md").is_file():
        print("FAIL: AGENTS.md is missing at the repository root.", file=sys.stderr)
        return 1

    allowlist = load_allowlist()
    oversized = []
    compiled = 0
    for rel in tracked_files():
        path = ROOT / rel
        if not path.is_file():
            continue
        if rel.endswith(".py"):
            py_compile.compile(str(path), doraise=True)
            compiled += 1
        size = path.stat().st_size
        if size > MAX_BYTES and rel not in allowlist:
            with path.open("rb") as fh:
                head = fh.read(len(LFS_PREFIX))
            if head != LFS_PREFIX:
                oversized.append((rel, size))

    if oversized:
        print(
            f"FAIL: Tracked files exceed {MAX_BYTES:,} bytes without Git LFS or legacy allowlist:",
            file=sys.stderr,
        )
        for rel, size in oversized:
            print(f"  {rel}: {size:,} bytes", file=sys.stderr)
        print(
            "Use Git LFS, GitHub Release assets, or an external manifest instead of committing new large binaries.",
            file=sys.stderr,
        )
        return 1

    print(
        f"Guardrails OK: AGENTS.md present, {compiled} Python files compiled, {len(allowlist)} legacy large files allowlisted."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
