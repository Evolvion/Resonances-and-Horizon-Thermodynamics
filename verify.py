"""Verify the offline reader and the paper's calculations. Lean is opt-in."""
import argparse
from collections import Counter
from html.parser import HTMLParser
from pathlib import Path
import re
import subprocess
import sys
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parent
PAGES = ("index.html", "letter.html", "lean.html")
PDF = "Resonances-and-Horizon-Thermodynamics.pdf"


class Document(HTMLParser):
    def __init__(self, path):
        super().__init__()
        self.path = path
        self.ids, self.links, self.types, self.equations = set(), [], Counter(), []
        self.formulas = self.proofs = self.tables = self.citations = 0
        self.pages = 0
        self.contacts = []
        self.targets = {}
        self.feed(path.read_text())
        self.close()

    def handle_starttag(self, tag, attrs):
        data = dict(attrs)
        ident = data.get("id")
        if ident == "paper":
            self.pages = int(data["data-pages"])
        if ident:
            if ident in self.ids:
                raise ValueError(f"{self.path.name} has duplicate ID {ident}")
            self.ids.add(ident)
            self.citations += ident.startswith("bib-")
        for key in ("href", "src", "for", "aria-labelledby", "aria-controls"):
            if key not in data:
                continue
            url = data[key]
            if key in ("href", "src"):
                parts = urlsplit(url)
                if tag == "a" and key == "href" and parts.scheme == "mailto":
                    self.contacts.append(url)
                    continue
                if parts.scheme or parts.netloc:
                    if tag != "a" or parts.scheme not in ("http", "https"):
                        raise ValueError(f"Unexpected external asset in {self.path.name}: {url}")
                    continue
                self.links.append((unquote(parts.path) or self.path.name, unquote(parts.fragment)))
            else:
                self.links.extend((self.path.name, token) for token in url.split())
        kind = data.get("data-type")
        if kind:
            self.types[kind] += 1
            if not (ident and data.get("data-title") and 1 <= int(data["data-page"]) <= self.pages):
                raise ValueError(f"Invalid reader target {ident}")
            self.targets[ident] = data["data-title"]
            if kind == "equation":
                self.equations.append(int(data["data-title"].split()[1]))
                if not data["data-note"]:
                    raise ValueError(f"Missing explanation at {ident}")
        self.formulas += tag == "math"
        self.proofs += data.get("class") == "proof"
        self.tables += tag == "table"
        if tag == "merror":
            raise ValueError("Invalid MathML")


def site():
    from guide.reader import author_email

    pdfs = [p for p in ROOT.rglob("*.pdf") if ".git" not in p.parts]
    if pdfs != [ROOT / PDF]:
        raise ValueError("Expected one canonical article PDF")
    docs = {name: Document(ROOT / name) for name in PAGES}
    article = docs["letter.html"]
    if article.contacts != ["mailto:" + author_email()]:
        raise ValueError("The reader's email link must match the article")
    count = 0
    for name, doc in docs.items():
        for path, target in doc.links:
            dest = (ROOT / path).resolve()
            valid = ROOT in dest.parents and dest.is_file()
            if target:
                if path == PDF:
                    valid &= bool(re.fullmatch(r"page=\d+", target)) and 1 <= int(target[5:]) <= article.pages
                else:
                    valid &= path in docs and target in docs[path].ids
            if not valid:
                raise ValueError(f"Broken reference in {name}: {path}#{target}")
            count += 1
    expected = dict(theorem=10, lemma=6, proposition=23, corollary=1,
                    remark=1, definition=1, figure=1, equation=107)
    if any(article.types[k] != v for k, v in expected.items()):
        raise ValueError(article.types)
    if article.equations != list(range(1, expected["equation"]+1)):
        raise ValueError("Nonconsecutive equation numbers")
    if (article.proofs, article.tables, article.citations) != (42, 8, 40):
        raise ValueError("The reader lost material from the article")
    for name in ("index.html", "lean.html"):
        anchors = re.findall(r'href="letter\.html#([^"]+)">(?:Read )?[Ee]quation \(?(\d+)', (ROOT / name).read_text())
        for key, n in anchors:
            if article.targets[key].split()[1] != n:
                raise ValueError(f"{name} cites equation {n} for {key}")
    print(f"Checked {count} local references, {article.formulas} MathML expressions, "
          f"{len(article.equations)} numbered equations, {article.proofs} proofs and "
          f"{article.citations} bibliography entries.", flush=True)


def lean():
    where = ROOT / "lean"
    source = (where / "Inverse.lean").read_text()
    names = re.findall(r"^theorem (\w+)", source, re.M)
    if names != ["twoOvertones", "quarticProduct", "cubicProduct"]:
        raise ValueError("Check the list of Lean theorems")
    report = "\n".join(f"#print axioms PhotonSphere.{name}" for name in names)
    proc = subprocess.run(["lean", "-DwarningAsError=true", "--stdin"], cwd=where, text=True,
                          input=source + "\n" + report + "\n", stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT)
    print(proc.stdout, end="")
    proc.check_returncode()
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    for name in names:
        used = re.search(r"'PhotonSphere\." + name + r"' depends on axioms: \[([^\]]*)\]", proc.stdout)
        if not used or not set(used[1].split(", ")) <= allowed:
            raise ValueError(f"Check the axioms of {name}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--lean", action="store_true", help="only run the three optional Lean checks")
    mode.add_argument("--site", action="store_true", help="only check local files and links")
    args = parser.parse_args()
    if args.lean:
        lean()
        return
    site()
    if not args.site:
        subprocess.run([sys.executable, "-B", "checks/checks.py"], cwd=ROOT, check=True)


if __name__ == "__main__":
    main()
