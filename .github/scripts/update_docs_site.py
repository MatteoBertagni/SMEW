"""Assemble the versioned GitHub Pages tree and update switcher.json."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import re
import shutil

_VERSION_RE = re.compile(
    r"^v?(?P<major>\d+)(?:\.(?P<minor>\d+))?(?:\.(?P<patch>\d+))?"
    r"(?:(?P<pre_kind>a|alpha|b|beta|rc|dev|post)\.?(?P<pre_num>\d*))?$",
    re.IGNORECASE,
)
_PRE_ORDER = {
    "dev": 0,
    "a": 1,
    "alpha": 1,
    "b": 2,
    "beta": 2,
    "rc": 3,
    None: 4,
    "post": 5,
}


def _version_sort_key(version: str) -> tuple[int, tuple[int, ...], int, int, str]:
    """Return a sort key where higher releases compare greater."""
    match = _VERSION_RE.match(version.strip())
    if not match:
        return (0, (), 0, 0, version)
    nums = tuple(
        int(match.group(part)) if match.group(part) is not None else 0
        for part in ("major", "minor", "patch")
    )
    pre_kind = match.group("pre_kind").lower() if match.group("pre_kind") else None
    pre_num = int(match.group("pre_num")) if match.group("pre_num") else 0
    return (1, nums, _PRE_ORDER.get(pre_kind, 0), pre_num, version)


def _replace_tree(src: Path, dst: Path) -> None:
    if dst.exists():
        shutil.rmtree(dst)
    shutil.copytree(src, dst)


def _write_redirect(site_dir: Path, target: str) -> None:
    html = (
        "<!doctype html>\n"
        '<html lang="en">\n'
        "<head>\n"
        '  <meta charset="utf-8">\n'
        f'  <meta http-equiv="refresh" content="0; url={target}">\n'
        f'  <link rel="canonical" href="{target}">\n'
        "  <title>SMEW Documentation</title>\n"
        "</head>\n"
        "<body>\n"
        f'  <p>Redirecting to <a href="{target}">SMEW documentation</a>.</p>\n'
        "</body>\n"
        "</html>\n"
    )
    (site_dir / "index.html").write_text(html, encoding="utf-8")


def update_site(
    site_dir: Path,
    html_dir: Path,
    version: str,
    base_url: str,
    *,
    prerelease: bool = False,
) -> None:
    version = version.strip()
    if not version or "/" in version or "\\" in version or version in {".", "..", "stable"}:
        raise ValueError(f"Invalid documentation version: {version!r}")

    base_url = base_url.rstrip("/") + "/"
    site_dir.mkdir(parents=True, exist_ok=True)
    (site_dir / ".nojekyll").touch()

    _replace_tree(html_dir, site_dir / version)

    switcher_path = site_dir / "switcher.json"
    entries: list[dict] = []
    if switcher_path.exists():
        entries = json.loads(switcher_path.read_text(encoding="utf-8"))

    by_version: dict[str, dict] = {
        entry["version"]: dict(entry) for entry in entries if "version" in entry
    }

    current_preferred = next(
        (ver for ver, entry in by_version.items() if entry.get("preferred")),
        None,
    )

    if version == "dev":
        by_version["dev"] = {
            "name": "dev",
            "version": "dev",
            "url": f"{base_url}dev/",
        }
    else:
        promote_stable = not prerelease and (
            current_preferred is None
            or _version_sort_key(version) >= _version_sort_key(current_preferred)
        )
        if promote_stable:
            _replace_tree(html_dir, site_dir / "stable")
            for existing_ver, entry in by_version.items():
                entry.pop("preferred", None)
                if existing_ver != "dev":
                    entry["name"] = existing_ver
                    entry["url"] = f"{base_url}{existing_ver}/"
            by_version[version] = {
                "name": f"{version} (stable)",
                "version": version,
                "url": f"{base_url}stable/",
                "preferred": True,
            }
        else:
            by_version[version] = {
                "name": version,
                "version": version,
                "url": f"{base_url}{version}/",
            }

    dev_entry = [by_version["dev"]] if "dev" in by_version else []
    release_entries = sorted(
        (entry for ver, entry in by_version.items() if ver != "dev"),
        key=lambda entry: _version_sort_key(entry["version"]),
        reverse=True,
    )
    ordered = dev_entry + release_entries
    switcher_path.write_text(
        json.dumps(ordered, indent=2) + "\n",
        encoding="utf-8",
    )

    redirect_target = "stable/" if (site_dir / "stable").is_dir() else "dev/"
    _write_redirect(site_dir, redirect_target)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--site-dir", type=Path, required=True)
    parser.add_argument("--html-dir", type=Path, required=True)
    parser.add_argument("--version", required=True)
    parser.add_argument("--base-url", required=True)
    parser.add_argument("--prerelease", action="store_true")
    args = parser.parse_args()
    update_site(
        args.site_dir,
        args.html_dir,
        args.version,
        args.base_url,
        prerelease=args.prerelease,
    )


if __name__ == "__main__":
    main()
