"""Convert the typeset article to local HTML with the original anchors and MathML."""
from html import escape
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[1]
GUIDE = ROOT / "guide"
PAPER = ROOT / "paper"
PDF = "Resonances-and-Horizon-Thermodynamics.pdf"
TITLE = "What Photon-Sphere Resonances Determine About Black-Hole Geometry and Thermodynamics"
GROUPS = "theorem|proposition|corollary|lemma|definition|remark"
LABEL = r"\\label\{([^}]+)\}"
# The source is intentionally small enough to recognize its block structure here.
# Pandoc handles the TeX within each block, including all mathematical expressions.
BLOCK = re.compile(
    r"\\begin\{(?P<env>equation|align\*?|center|figure)\}(?P<inner>.*?)\\end\{(?P=env)\}"
    r"|\\\[(?P<display>.*?)\\\]"
    r"|\\(?P<level>section|subsection)\{(?P<title>[^}]+)\}"
    r"(?:\s*\\label\{(?P<seclabel>[^}]+)\})?"
    r"|\\(?P<side>begin|end)\{(?P<kind>" + GROUPS + r"|abstract|enumerate|proof)\}"
    r"(?:\[(?P<caption>[^\]]+)\])?(?:\s*\\label\{(?P<lab>[^}]+)\})?"
    r"|\\(?P<cmd>item|appendix)\b", re.S)
AUX = re.compile(r"^\\newlabel\{(.*?)\}\{\{(.*?)\}\{(\d+)\}\{(.*)\}\{([^{}]+)\}\{\}\}", re.M)
REF = re.compile(r"\\(?P<type>eqref|ref|cite)(?:\[(?P<note>.*?)\])?\{(?P<keys>[^}]+)\}", re.S)
PANDOC = ["pandoc", "-f", "latex", "-t", "html5", "--wrap=none", "--math-method=mathml"]
DELIM = "ZXBLOCKENDXZ"


def anchor(key):
    return key.replace(":", "-").replace(".", "-")


def author_email():
    tex = (PAPER / "article.tex").read_text()
    match = re.search(r"\\newcommand\{\\authoremail\}\{([\w.+-]+@[\w.-]+)\}", tex)
    if not match:
        raise ValueError("Missing or invalid author email in the article")
    return match[1]


def source(stem="article"):
    src = (PAPER / (stem + ".tex")).read_text()
    if stem == "article":
        src = src[src.index(r"\begin{abstract}"):src.index(r"\phantomsection")]
        # The reader builds its own linked outline from the TeX headings.
        src = src.replace(r"\articlecontents", "")
    return re.sub(r"\\input\{([^}]+)\}", lambda m: source(m[1]), src)


def fig_svg(tex):
    """Reuse the actual quadratic Bezier segments and measured markers of Figure 1."""
    parts = ['<svg viewBox="0 0 458 185" role="img" aria-labelledby="graph-title" '
             'xmlns="http://www.w3.org/2000/svg"><title id="graph-title">Optical potential and '
             'transmission ratio for the three quartic exteriors</title>']
    def label(x, y, s, side="middle", bold=False):
        parts.append(f'<text x="{x}" y="{y}" text-anchor="{side}" font-size="{9 if bold else 8}" '
                     f'font-weight="{600 if bold else 400}">{s}</text>')
    for x, name, unit in [(30, "Optical potential   U / U꜀", "σ"),
                          (264, "Transmission ratio   Γℓ(b) / Γℓ(6)", "ω / Ω꜀")]:
        parts.append('<g fill="#203849">')
        label(x, 12, name, "start", True)
        label(x+92, 161, unit)
        for i in range(5):
            y = 135-i*27
            parts.append(f'<path d="M{x} {y}h184" stroke="#cedbdf" stroke-width=".5"/>')
            label(x-5, y+2.7, f"{i/4 if x==30 else .84+.04*i:g}", "end")
        parts.append(f'<path d="M{x} 23V135h184" fill="none" stroke="#536872" stroke-width=".65"/>')
        for i in range(6):
            label(x+i*36.8, 147, f"{i if x==30 else i/10:g}")
        parts.append('</g>')
    for i, (name, color, shape) in enumerate([("ink", "#174F67", "M-2,0a2,2 0 1,0 4,0a2,2 0 1,0 -4,0"),
            ("bronze", "#B05414", "M-2,-2h4v4h-4z"), ("plum", "#803D72", "M0,-2.5L2.5,2H-2.5Z")]):
        group = tex.split(r"{\color{" + name + "}")[1].split(r"\color{")[0]
        paths = re.findall(r"\\qbezier\((.*?)\)\((.*?)\)\((.*?)\)", group)
        parts.append(f'<g fill="{color}"><g transform="translate(3 181) scale(1 -1)" fill="none" '
                     f'stroke="{color}" stroke-width="1.15" stroke-linecap="round">')
        parts += [f'<path d="M{p}Q{c} {q}"/>' for p, c, q in paths]
        parts.append('</g>')
        x, y = re.search(r"\\put\(([\d.]+),([\d.]+)\)", group).groups()
        for u, v in [(float(x)+3, 181-float(y)), (48+i*140, 176)]:
            parts.append(f'<path transform="translate({u} {v})" d="{shape}"/>')
        label(56+140*i, 179, f"b = {i+6}    Rₕ² = {15-i}", "start")
        parts.append('</g>')
    return "".join(parts) + "</svg>"


class Reader:
    def __init__(self, work):
        aux = (work / "article.aux").read_text()
        self.last_page = int(re.search(r"\\@abspage@last\{(\d+)\}", aux)[1])
        self.references_page = int(re.search(r"\\contentsline \{section\}\{References\}\{(\d+)\}", aux)[1])
        self.labels = {k: (n, p) for k, n, p, title, kind in AUX.findall(aux)}
        self.headings = iter(re.findall(r"\\contentsline \{(?:sub)?section\}\{\\numberline "
                                       r"\{([^}]+)\}.*?\}\{(\d+)\}", aux))
        self.works = (work / "article.bbl").read_text().split(r"\end{thebibliography}")[0]
        self.refs = dict(re.findall(r"\\bibcite\{([^}]+)\}\{(\d+)\}", aux))
        self.fragments, self.links, self.html, self.toc = [], [], [], []
        self.visited, self.entries = set(), []
        self.equations = self.passages = self.proofs = self.tables = self.items = 0
        self.unit = "abstract"
        self.notes = {}
        for line in (GUIDE / "notes.txt").read_text().splitlines():
            if line.strip():
                k, short, text = line.split("|")
                if k in self.notes:
                    raise ValueError(f"Duplicate note for {k}")
                self.notes[k] = (short, text)

    def ref(self, m):
        key = m["keys"]
        if m["type"] == "cite":
            keys = [k.strip() for k in key.split(",")]
            refs = [f'<a href="#bib-{k}">{self.refs[k]}</a>' for k in keys]
            detail = (m["note"] or "").replace(r"\S", "§").replace("~", " ").replace("--", "–")
            link = "[" + ", ".join(refs) + (", " + escape(detail) if detail else "") + "]"
        else:
            n = self.labels[key][0]
            text = f"({n})" if m["type"] == "eqref" else n
            link = f'<a href="#{anchor(key)}">{text}</a>'
        self.links.append(link)
        return f"ZXREF{len(self.links)-1}XZ"

    def tex(self, s):
        s = re.sub(r"\\rm\s+([A-Za-z,]+)", lambda m: r"\mathrm{" + m[1] + "}", s)
        s = re.sub(r"\\dd\b", lambda _: r"\mathrm{d}", s)
        s = re.sub(r"\\(?:qedhere|nonumber|newblock|clearpage|noindent|medskip|small)\b", " ", s)
        s = re.sub(r"\s+", " ", s).strip()
        s = REF.sub(self.ref, s)
        if not s:
            return ""
        self.fragments.append(s)
        return f"ZXHTML{len(self.fragments)-1}XZ"

    def attrs(self, key, kind, page, label):
        if key in self.visited:
            raise ValueError(f"Duplicate block {key}")
        self.visited.add(key)
        short, note = self.notes.get(key, ("", ""))
        aid = anchor(key)
        title = label + (" · " + short if short else "")
        self.entries.append((aid, title, kind))
        return (f'id="{aid}" data-unit="{self.unit}" data-type="{kind}" '
                f'data-page="{page}" data-title="{escape(title)}" data-note="{escape(note)}"')

    @staticmethod
    def mark(key, label):
        return f'<a class="marker" href="#{anchor(key)}" aria-label="Inspect {escape(label)}">{label}</a>'

    def paragraphs(self, s):
        for para in re.split(r"\n\s*\n", s):
            html = self.tex(para)
            if html:
                self.passages += 1
                self.html.append(f'<p id="p{self.passages}">{html}</p>')

    def display(self, tex, aligned=False):
        keys = re.findall(LABEL, tex)
        if len(keys) > 1:
            for row in tex.split(r"\\"):
                if not re.search(LABEL, row):
                    raise ValueError(row)
                self.display(row.replace("&", ""))
            return
        tex = re.sub(LABEL, "", tex).strip()
        if aligned:
            tex = r"\begin{aligned} " + tex + r" \end{aligned}"
        # Center the common heading over the five equally spaced sample columns.
        tex = tex.replace(r"\multicolumn{5}{c}{x}", "&&x&&")
        html = self.tex(r"\[ " + tex + r" \]")
        self.passages += 1
        attrs = f'id="p{self.passages}"'
        mark = ""
        if keys:
            k = keys[0]
            n, page = self.labels[k]
            self.equations += 1
            if int(n) != self.equations:
                raise ValueError("Unexpected equation order at " + k)
            attrs = self.attrs(k, "equation", page, "Equation " + n)
            mark = self.mark(k, f"({n})")
        self.html.append(f'<div class="formula" {attrs}><div class="scroll-math">{html}</div>{mark}</div>')

    def table(self, tex):
        self.tables += 1
        spec = tex.split(r"\begin{tabular}", 1)[1]
        balance = 0
        for i, c in enumerate(spec):
            balance += (c == "{") - (c == "}")
            if not balance and c == "}":
                spec = spec[i+1:].split(r"\end{tabular}")[0]
                break
        spec = re.sub(r"\\(?:hline|toprule|midrule|bottomrule|addlinespace)(?:\[[^\]]+\])?", " ", spec)
        rows = [r for r in re.split(r"\\\\(?:\[[^\]]+\])?", spec) if r.strip()]
        self.html.append(f'<div id="table-{self.tables}" class="scroll-table"><table>')
        for i, row in enumerate(rows):
            tag = "th" if i == 0 else "td"
            cols = "".join(f"<{tag}>{self.tex(x)}</{tag}>" for x in row.split("&"))
            self.html.append("<tr>" + cols + "</tr>")
        self.html.append('</table></div>')

    def heading(self, m):
        level = 2 if m["level"] == "section" else 3
        n, page = next(self.headings)
        key = m["seclabel"] or ("part-" + n)
        title = m["title"].replace(r'\"o', "ö").replace("--", "–")
        if level == 2:
            self.unit = anchor(key)
        attrs = self.attrs(key, "section", page, n + "  " + title)
        self.toc.append((level, anchor(key), n, title))
        self.html.append(f'<h{level} {attrs}>{self.mark(key,n)} {self.tex(m["title"])}</h{level}>')

    def env(self, m):
        k, lab, cap = m["kind"], m["lab"], m["caption"]
        if m["side"] == "end":
            if k == "enumerate":
                self.html.append('</li></ol>')
            elif k == "proof":
                self.html.append('<span class="qed" aria-label="End of proof">□</span></div>')
            else:
                self.html.append('</div>')
        elif k == "enumerate":
            self.items = 0
            self.html.append("<ol>")
        elif k == "abstract":
            self.toc.append((2, "abstract", "", "Abstract"))
            attrs = self.attrs("abstract", "section", 1, "Abstract")
            self.html.append(f'<div class="abstract" {attrs}><h2>Abstract</h2>')
        elif k == "proof":
            self.proofs += 1
            self.html.append(f'<div class="proof" id="proof-{self.proofs}"><h4>{self.tex(cap or "Proof")}</h4>')
        else:
            n, p = self.labels[lab]
            name = k.title() + " " + n
            attrs = self.attrs(lab, k, p, name)
            extra = " · " + self.tex(cap) if cap else ""
            self.html.append(f'<div class="statement {k}" {attrs}><h4>{self.mark(lab,name)}{extra}</h4>')

    def article(self):
        src = source()
        last = 0
        for m in BLOCK.finditer(src):
            self.paragraphs(src[last:m.start()])
            last = m.end()
            if m["level"]:
                self.heading(m)
            elif m["kind"]:
                self.env(m)
            elif m["cmd"] == "item":
                self.html.append(("</li>" if self.items else "") + "<li>")
                self.items += 1
            elif m["cmd"] == "appendix":
                continue
            elif m["env"] == "center":
                self.table(m["inner"])
            elif m["env"] == "figure":
                caption = m["inner"].split(r"\caption{")[1].split(r"\label")[0].strip()[:-1]
                attrs = self.attrs("fig:triple", "figure", self.labels["fig:triple"][1], "Figure 1")
                self.html.append(f'<figure {attrs}>{fig_svg(m["inner"])}<figcaption>'
                                 f'{self.mark("fig:triple","Figure 1")} · {self.tex(caption)}</figcaption></figure>')
            else:
                self.display(m["inner"] or m["display"], m["env"] in ("align", "align*"))
        self.paragraphs(src[last:])
        self.bibliography()
        missing = (set(self.labels) | set(self.notes)) - self.visited
        if missing:
            raise ValueError(f"Unmatched labels {missing}")
        return self.render()

    def bibliography(self):
        self.unit = "references"
        self.toc.append((2, "references", "", "References"))
        attrs = self.attrs("references", "section", self.references_page, "References")
        self.html.append(f'<h2 {attrs}>References</h2><ol class="references">')
        bib = re.split(r"\\bibitem\{([^}]+)\}", self.works)
        for i in range(1, len(bib), 2):
            key = bib[i]
            if int(self.refs[key]) != (i+1)//2:
                raise ValueError(key)
            self.html.append(f'<li id="bib-{key}">{self.tex(bib[i+1])}</li>')
        self.html.append("</ol>")

    def render(self):
        batch = ("\n\n" + DELIM + "\n\n").join(self.fragments)
        result = subprocess.run(PANDOC, text=True, input=batch, capture_output=True)
        if result.returncode or result.stderr.strip():
            raise ValueError(result.stderr[:2000])
        converted = result.stdout.split(f"<p>{DELIM}</p>")
        if len(converted) != len(self.fragments):
            raise ValueError(f"Expected {len(self.fragments)} conversions, got {len(converted)}")
        for i, part in enumerate(converted):
            part = part.strip()
            if part.startswith("<p>") and part.endswith("</p>"):
                part = part[3:-4]
            if not part or "<p>" in part:
                raise ValueError((self.fragments[i], part[:200]))
            converted[i] = part
        html = re.sub(r"ZXHTML(\d+)XZ", lambda m: converted[int(m[1])], "\n".join(self.html))
        return re.sub(r"ZXREF(\d+)XZ", lambda m: self.links[int(m[1])], html)
