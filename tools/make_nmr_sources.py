"""Writes NMR-DATA-SOURCES.txt: the articles whose spectra Formula's NMR prediction has learnt from,
with authors and licences. The licences (Creative Commons Attribution) ask for this credit.

    python3 tools/make_nmr_sources.py first-report.md provenance.tsv [provenance.tsv ...]

The provenance files list the articles of the other reports. The details of the first report's articles
come from PubMed (only their DOIs are sent)."""
import csv, json, ssl, sys, time, urllib.parse, urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
csv.field_size_limit(10**8)
report, provenance = sys.argv[1], sys.argv[2:]
ctx = ssl.create_default_context(cafile="/etc/ssl/cert.pem") if Path("/etc/ssl/cert.pem").exists() else None


def ask(tool, **q):
    q.update(db="pubmed", retmode="json")
    r = urllib.request.Request(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/{tool}.fcgi", data=urllib.parse.urlencode(q).encode(), headers={"User-Agent": "source-list/1.0"})
    time.sleep(0.5)
    return json.load(urllib.request.urlopen(r, timeout=60, context=ctx))


skip = {l.split()[0] for l in (HERE / "nmr_not_used.txt").read_text().splitlines() if l.strip()}
first = set()
for block in Path(report).read_text(encoding="utf8").split("### COMPOUND")[1:]:
    d = dict(l.split(":", 1) for l in block.splitlines() if ":" in l)
    doi = d.get("Source", "").split(",")[0].strip()
    if d.get("SMILES", "").strip() and (doi.lower().split() or ["none"])[0] not in skip:
        first.add(doi)
first = sorted(first)
rows, missing = {}, []
for i in range(0, len(first), 40):
    part = first[i:i + 40]
    ids = ask("esearch", term=" OR ".join(f'"{d}"[doi]' for d in part), retmax=200)["esearchresult"]["idlist"]
    got = ask("esummary", id=",".join(ids))["result"] if ids else {}
    for k in ids:
        x = got[k]
        doi = next((a["value"] for a in x["articleids"] if a["idtype"] == "doi"), "")
        if doi.lower() not in {d.lower() for d in part}:
            continue
        au = [a["name"] for a in x["authors"] if a.get("authtype") == "Author"]
        rows[doi.lower()] = (au[0] + (" et al." if len(au) > 1 else "") if au else "", x["title"].rstrip("."), x["fulljournalname"], x["pubdate"][:4], "CC BY", "https://creativecommons.org/licenses/by/4.0/")
missing = [d for d in first if d.lower() not in rows]
for r in (r for p in provenance for r in csv.DictReader(open(p, encoding="utf8"), delimiter="\t", quoting=csv.QUOTE_NONE)):
    url = r["Licence URL"] if r["Licence URL"].startswith("http") else "https://creativecommons.org/licenses/by/4.0/"
    rows.setdefault(r["DOI"].lower(), (r["Authors"], r["Title"].rstrip("."), r["Journal"], r["Year"], r["Licence"], url))
out = [
    "Sources of the NMR data in Formula",
    "==================================",
    "",
    f"Formula's NMR prediction has learnt from the 1H, 13C, 19F, 31P and 15N shifts printed in these {len(rows) + len(missing)} open-access",
    "articles. Formula contains no text or pictures of the articles and no list of their spectra: the",
    "shifts were matched to the structures and combined into corrections for kinds of surroundings.",
    "The articles are under the Creative Commons Attribution licence (CC BY) named in each line:",
    "CC BY 4.0: https://creativecommons.org/licenses/by/4.0/",
    "CC BY 3.0: https://creativecommons.org/licenses/by/3.0/",
    "CC BY 2.5: https://creativecommons.org/licenses/by/2.5/",
    "CC BY 2.0: https://creativecommons.org/licenses/by/2.0/",
    "The authors have not reviewed or approved Formula.",
    "",
]
for doi, (au, ti, jo, yr, li, _) in sorted(rows.items(), key=lambda x: (x[1][0].lower(), x[0])):
    out.append(f"{au} {ti}. {jo} {yr}. https://doi.org/{doi} ({li})")
out += [f"https://doi.org/{d} (CC BY)" for d in missing]
(HERE.parent / "NMR-DATA-SOURCES.txt").write_text("\n".join(out) + "\n", encoding="utf8")
print(len(rows), "articles;", "without details:", missing)
