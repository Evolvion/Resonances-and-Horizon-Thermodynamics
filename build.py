"""Typeset the article in isolation. No Lean, Python packages or web tools required."""
import argparse
from contextlib import contextmanager
import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
PAPER = ROOT / "paper"
PDF = "Resonances-and-Horizon-Thermodynamics.pdf"
ISSUE = re.compile(
    r"Overfull \\[hv]box|Missing character|undefined references|multiply defined|"
    r"undefined citations|(?:Citation|Reference).*undefined|Warning--|"
    r"Token not allowed in a PDF string|Font shape .* undefined|"
    r"Label\(s\) may have changed|duplicate destination|unresolved cross",
    re.IGNORECASE,
)


@contextmanager
def compiled(offline):
    """Expose the final PDF, TeX label table and bibliography to the reader builder."""
    if not shutil.which("tectonic"):
        raise SystemExit("Install Tectonic to build the article.")
    with TemporaryDirectory(prefix="photon-sphere-") as tmp:
        work = Path(tmp)
        for pattern in ("*.tex", "*.bib"):
            for src in PAPER.glob(pattern):
                shutil.copyfile(src, work / src.name)
        cmd = ["tectonic", "--untrusted", "--keep-logs", "--keep-intermediates"]
        if offline:
            cmd.append("--only-cached")
        result = subprocess.run(cmd + ["article.tex"], cwd=work, text=True,
                                env=dict(os.environ, SOURCE_DATE_EPOCH="1798761600", TZ="UTC"),
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if result.returncode:
            raise SystemExit(result.stdout)
        logs = "\n".join((work / ("article." + suffix)).read_text(errors="replace")
                         for suffix in ("log", "blg"))
        problems = [line for line in logs.splitlines() if ISSUE.search(line)]
        if problems:
            raise SystemExit("\n".join(problems))
        yield work


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offline", action="store_true", help="use only cached TeX resources")
    parser.add_argument("--check", action="store_true", help="verify the existing output without changing it")
    parser.add_argument("--guide", action="store_true", help="also build the article reader, guide data and optional proof view")
    args = parser.parse_args()
    with compiled(args.offline) as work:
        outputs = {ROOT / PDF: (work / "article.pdf").read_bytes()}
        if args.guide:
            from guide.generate import generate
            outputs.update(generate(work))
        for dest, data in outputs.items():
            if args.check:
                if not dest.is_file() or dest.read_bytes() != data:
                    raise SystemExit(f"{dest.name} differs from a clean build")
                print("Matched", dest.relative_to(ROOT))
            else:
                dest.write_bytes(data)
                print("Built", dest.relative_to(ROOT))


if __name__ == "__main__":
    main()
