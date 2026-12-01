"""The README and the changelog link only to files and headings that exist, and
the changelog's newest entry is the current version."""

from __future__ import annotations

import re
from pathlib import Path

from pacusage import __version__

ROOT = Path(__file__).resolve().parents[2]
DOCUMENTS = ("README.md", "CHANGELOG.md")
LINK = re.compile(r"\[[^\]]*\]\(([^)\s]+)\)")


def heading_anchors(path: Path) -> set[str]:
    """GitHub's anchors for a Markdown file's headings: lowercase, punctuation
    other than hyphens and underscores dropped, spaces made hyphens."""
    anchors = set()
    in_code = False
    for line in path.read_text().splitlines():
        if line.startswith("```"):
            in_code = not in_code
        elif not in_code and (match := re.match(r"#{1,6} (.+)", line)):
            text = re.sub(r"[^\w\- ]", "", match.group(1).strip().lower())
            anchors.add(text.replace(" ", "-"))
    return anchors


def link_targets(path: Path) -> list[str]:
    """Markdown link targets outside code blocks and code spans."""
    text = re.sub(r"```.*?```", "", path.read_text(), flags=re.DOTALL)
    return LINK.findall(re.sub(r"`[^`]*`", "", text))


def test_links_point_to_files_and_headings_that_exist() -> None:
    for name in DOCUMENTS:
        source = ROOT / name
        targets = link_targets(source)
        assert targets, f"{name} has no links to check"
        for target in targets:
            if re.match(r"[a-z]+:", target):
                continue
            file_part, _, anchor = target.partition("#")
            path = source.parent / file_part if file_part else source
            assert path.is_file(), f"{name}: {target} names a missing file"
            if anchor and path.suffix == ".md":
                assert anchor in heading_anchors(path), f"{name}: {target} names no heading"


def test_the_changelog_starts_with_the_current_version() -> None:
    versions = re.findall(r"^## (\S+)", (ROOT / "CHANGELOG.md").read_text(), re.MULTILINE)
    assert versions[0] == __version__
