"""Step 04b (descriptive): is release 2.0.19 still the current BioGRID-ORCS release, is its human archive unchanged,
and do the live record pages of the three screens carry a correction note?

Reads the files that fetch_data.sh saves in DL/release_check/ (the Latest-Release listing, the SHA-256 of the current
human archive, the three record pages, and the date of the check) and writes results/release_check.json.
"""
import datetime
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, ORCS_REL, RES, SCREENS, dump  # noqa: E402

RC = DL / "release_check"
# SHA-256 of the release 2.0.19 human archive analyzed here (fetch_data.sh verifies the downloaded copy against it).
ANALYZED_SHA256 = "104aba53df0616a0d0fe329985b9fce8225b1b993089c7dae26a28683411c815"
CORRECTION_WORDS = re.compile(r"correct|errat|retract", re.I)


def main():
    date = datetime.date.fromisoformat((RC / "check_date.txt").read_text().strip())
    listing = (RC / "latest_listing.html").read_text()
    listed = sorted(set(re.findall(r"BioGRID ORCS Release (\d+\.\d+\.\d+)", listing)))
    if len(listed) != 1:
        raise RuntimeError(f"expected one release on the Latest-Release listing, found {listed}")
    sha = (RC / "latest_human_archive.sha256").read_text().strip()
    if not re.fullmatch(r"[0-9a-f]{64}", sha):
        raise RuntimeError(f"malformed SHA-256 in {RC / 'latest_human_archive.sha256'}: {sha!r}")
    pages = {}
    for sid, _ in SCREENS:
        html = (RC / f"screen_{sid}.html").read_text()
        shown = sorted(set(re.findall(r"<strong>BioGRID ORCS</strong>\s*<sup>([\d.]+)</sup>", html)))
        if f"Screen/{sid}" not in html or not shown:
            raise RuntimeError(f"screen_{sid}.html does not look like the ORCS record page of screen {sid}")
        pages[sid] = {"release_shown": shown, "n_correction_words": len(CORRECTION_WORDS.findall(html))}
    out = {
        "check_date": date.isoformat(),
        "check_date_text": f"{date:%B} {date.day}, {date.year}",
        "latest_release_listed": listed[0],
        "latest_release_is_analyzed": listed[0] == ORCS_REL,
        "latest_human_archive_sha256": sha,
        "latest_archive_equals_analyzed": sha == ANALYZED_SHA256,
        "record_pages": pages,
        "n_record_pages": len(pages),
        "n_record_pages_showing_analyzed_release": sum(p["release_shown"] == [ORCS_REL] for p in pages.values()),
        "n_record_pages_with_correction_words": sum(p["n_correction_words"] > 0 for p in pages.values()),
    }
    dump(out, RES / "release_check.json")
    print(out)


if __name__ == "__main__":
    main()
