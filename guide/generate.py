"""Build the reader, the source view and the small numerical data file."""
from decimal import Decimal as D, localcontext
from html import escape
import json
import math
import re
import sys

from .reader import GUIDE, ROOT, PAPER, TITLE, PDF, Reader, author_email

MODULES = [
    ("checks", "Controls, static limits and magnetic example", "app-mag-check"),
    ("check_poles", "Outgoing poles and local coefficients", "part-B-1"),
    ("check_probes", "Vector and axial normalizations", "thm-probes"),
    ("check_quartic", "Four-dimensional inverse and permutations", "thm-quartic"),
    ("check_cubic", "Five-dimensional inverse and extrapolation", "app-cubic"),
    ("check_low_degree", "Finite-degree noise experiment", "app-small"),
    ("check_geometry", "Signed exchanges, peak cubic and energy inequalities", "prop-explicit-dec"),
    ("check_static", "Displaced transmission and trace terms", "part-B-3"),
    ("check_metric", "Optical profile and norming data", "part-B-4"),
    ("check_scattering", "Real-frequency scattering and threshold ratios", "app-flux"),
]

LINES = [
    ("twoOvertones", "Two overtone labels", "q-spec", 72,
     "Take two distinct values of N². If two affine expressions agree at both, their constant "
     "and linear coefficients coincide. This justifies interpolating X in either dimension.",
     "The existence of the expansion and its affine dependence on N² are inputs."),
    ("quarticProduct", "One damping correction", "q-one-damping", 75,
     "Substitute the identities for C₀ and K into the measured damping relation. The result "
     "isolates (28 + 80N²) Ω²m², where m is the four-dimensional product.",
     "The hypotheses supply the local residue identities. Selecting a physical positive root "
     "and checking the admissible metrics are separate steps."),
    ("cubicProduct", "Peak and product in five dimensions", "cu-inverse", 96,
     "Eliminate the local coefficients c and a to recover the peak and the square of the "
     "five-dimensional product. Here p denotes the positive square root of the peak value of p(v).",
     "The hypotheses include stationarity, the coefficient relations and the normalization "
     "B = 4m. The code proves the identities after clearing denominators."),
]


def template(name, **values):
    page = (GUIDE / (name + ".html.in")).read_text()
    for key, value in values.items():
        page = page.replace("@@" + key + "@@", value)
    if re.search(r"@@[A-Z]+@@", page):
        raise ValueError(f"Unfilled template value in {name}")
    return page


def page(body, key, title, script=""):
    # The guide is the single source of the common navigation.
    index = (ROOT / "index.html").read_text()
    header = re.search(r"<header .*?</header>", index, re.S)[0]
    header = header.replace(' aria-current="page"', "").replace(
        f'href="{key}.html"', f'href="{key}.html" aria-current="page"')
    return template("base", NAME=key, TITLE=escape(title), HEADER=header, BODY=body,
                    SCRIPT=f'<script src="guide/{script}.js" defer></script>' if script else "").encode()


def reader_view(work):
    reader = Reader(work)
    body = reader.article()
    if set(reader.labels) - set(reader.notes):
        raise ValueError("A labeled result needs a reading note")
    if (reader.equations, reader.proofs, len(reader.refs)) != (107, 42, 40):
        raise ValueError("Update the checks and reader totals to match the article")
    toc = "\n".join(f'<a href="#{aid}" class="level-{level}"><span>{n}</span>{escape(t)}</a>'
                    for level, aid, n, t in reader.toc)
    article = template("reader", TITLE=TITLE, TOC=toc, CONTENT=body, PDF=PDF,
                       PAGES=str(reader.last_page), EMAIL=escape(author_email()))
    return page(article, "letter", TITLE, "reader")


def lean_view():
    lean = (ROOT / "lean/Inverse.lean").read_text()
    intro, *parts = lean.split("/-- ")
    if len(parts) != len(LINES):
        raise ValueError("Update the Lean guide to match the source")
    cards = []
    for i, (name, title, anchor, eq, meaning, assumed) in enumerate(LINES):
        code = parts[i].split("-/", 1)[1].split("end PhotonSphere")[0].strip()
        if not code.startswith("theorem " + name + " "):
            raise ValueError(name)
        start = lean[:lean.index(code)].count("\n") + 1
        cards.append(template("proof", ID=name, INDEX=f"0{i+1}", TITLE=title,
                              ANCHOR=anchor, EQ=str(eq), CLAIM=meaning, SCOPE=assumed,
                              CODE=escape(code), LINE=str(start)))
    checks = "\n".join(f'<li><a href="checks/{name}.py"><code>{name}.py</code> ↗</a>'
                       f'<a href="letter.html#{loc}">{desc} →</a></li>' for name, desc, loc in MODULES)
    view = template("lean", CARDS="\n".join(cards), CHECKS=checks, INTRO=escape(intro.strip()),
                    TOOLCHAIN=(ROOT / "lean/lean-toolchain").read_text().strip())
    return page(view, "lean", "Algebra and numerical checks · Photon spheres", "lean")


def poles():
    """Recreate Appendix B.8 data with the published continued fraction implementation."""
    sys.path.insert(0, str(ROOT / "checks"))
    try:
        from check_low_degree import seed, estimate, flavor_pole, multiply, quartic
    finally:
        sys.path.pop(0)
    configs = [
        ("rn", D(".5"), D("6.25"), (2, 2, D("2.5")), multiply(*([[1.5, 1]]*4))),
        ("stu", D(1), D(84), (8, 9, 10), quartic(8, 9, 10, 84)),
        ("dec", D(1), D(55), (6, 7, 8), quartic(6, 7, 8, 55)),
    ]
    rows = {}
    with localcontext() as ctx:
        ctx.prec = 70
        for key, mass, k0, lengths, h in configs:
            omega, lam = seed(float(mass), h)
            for tag, degrees in [("low", [2, 3, 4, 5]), ("high", [7, 10, 13, 16])]:
                samples = {(ell, j): flavor_pole(mass, k0, tuple(map(D, lengths)), ell,
                                                j, 800, 76, omega, lam)
                           for ell in degrees for j in (0, 1)}
                values = [samples[e, j][i] for j, i in ((0, 0), (1, 0), (0, 1)) for e in degrees]
                baseline = estimate(degrees, values, validate=True)
                direction = []
                step = D("1e-16")
                for i, v in enumerate(values):
                    plus, minus = values.copy(), values.copy()
                    plus[i], minus[i] = v*(1+step), v*(1-step)
                    direction.append(1 if estimate(degrees, plus) > estimate(degrees, minus) else -1)
                shifted = [v*(1+D("1e-6")*s) for v, s in zip(values, direction)]
                rows[key+"-"+tag] = dict(degrees=degrees, values=list(map(float, values)),
                                         direction=direction, truth=float(mass), fit=float(baseline),
                                         ppm=float(estimate(degrees, shifted)))
    return rows


def data():
    tex = (PAPER / "checks.tex").read_text()
    table = tex.split(r"\begin{tabular}{@{}crrrrrrr@{}}")[1].split(r"\bottomrule")[0]
    mag = [list(map(float, row)) for row in re.findall(
        r"^\$([\d.]+)\$" + r"\s*&\s*\$([\d.]+)\$"*7, table, re.M)]
    if len(mag) != 4:
        raise ValueError("Missing Appendix B.6 magnetic benchmarks")
    modes = {}
    for gamma, numerator, val, diff, power in re.findall(
            r"^\s*([27]) & ([35])/2 & ([\d.]+) & [^&]+ & ([\d.]+)\\,10\^\{(-\d+)\}", tex, re.M):
        modes.setdefault(gamma, []).append([int(numerator), float(val), float(diff+"e"+power)])
    if set(modes) != {"2", "7"} or any([v[0] for v in rows] != [3, 5] for rows in modes.values()):
        raise ValueError("Check the two higher angular mode comparisons in Appendix B.6")
    sys.path.insert(0, str(ROOT / "checks"))
    try:
        from check_geometry import smooth_bounds
        # Send millionths rounded upward. Use exact rational arithmetic up to this point.
        bounds = [[math.ceil(10**6*x) for x in series] for series in smooth_bounds()]
    finally:
        sys.path.pop(0)
    values = json.dumps(dict(magnetic=mag, modes=modes, poles=poles(), bounds=bounds),
                        sort_keys=True, indent=2)
    return ("// Generated from the article and the numerical checks by build.py --guide.\n"
            "const examples = " + values + ";\n").encode()


def generate(work):
    return {ROOT / "letter.html": reader_view(work), ROOT / "lean.html": lean_view(),
            GUIDE / "data.js": data()}
