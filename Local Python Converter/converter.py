"""
Bio-Converter Pipeline
======================
Converts SBML, SBGN, and GPML files to CellDesigner-compatible XML.
"""

import subprocess
import sys
import re
from pathlib import Path
from collections import defaultdict

try:
    import libsbml
except ImportError:
    print("[ERROR] Run: pip install python-libsbml")
    sys.exit(1)

try:
    from lxml import etree
except ImportError:
    print("[ERROR] Run: pip install lxml")
    sys.exit(1)

try:
    import requests
except ImportError:
    print("[ERROR] Run: pip install requests")
    sys.exit(1)

# ── Paths ─────────────────────────────────────────────────────────────────────
BASE_DIR = Path(__file__).parent
JARS_DIR = BASE_DIR / "jars"
JAXB_DIR = JARS_DIR / "jaxb"
OUTPUT_DIR = BASE_DIR / "output"
TMP_DIR = BASE_DIR / "tmp"
CD2SBGNML_JAR  = JARS_DIR / "cd2sbgnml-0.4.5-app.jar"

SBGN_TO_CD_CLASS  = "fr.curie.cd2sbgnml.Sbgnml2CdScript"
CD_TO_SBGN_CLASS = "fr.curie.cd2sbgnml.Cd2SbgnmlScript"

L3_PACKAGES = ["layout", "render", "comp", "fbc", "groups", "qual", "multi", "distrib"]

# ── identifiers.org → urn:miriam mapping ──────────────────────────────────────
IDENTIFIERS_TO_URN = {
    "pubmed": "pubmed",
    "doi": "doi",
    "uniprot": "uniprot",
    "interpro": "interpro",
    "pfam": "pfam",
    "ncbigene": "ncbigene",
    "ensembl": "ensembl",
    "hgnc": "hgnc",
    "hgnc.symbol": "hgnc.symbol",
    "chebi": "obo.chebi",
    "kegg.compound": "kegg.compound",
    "kegg.reaction": "kegg.reaction",
    "kegg.pathway": "kegg.pathway",
    "kegg.genes": "kegg.genes",
    "hmdb": "hmdb",
    "pubchem.compound": "pubchem.compound",
    "pubchem.substance": "pubchem.substance",
    "reactome": "reactome",
    "wikipathways": "wikipathways",
    "rhea": "rhea",
    "go": "obo.go",
    "taxonomy": "taxonomy",
    "sgd": "sgd",
    "mgi": "mgi",
    "rgd": "rgd",
    "omim": "omim",
    "drugbank": "drugbank",
    "mirbase": "mirbase",
    "intact": "intact",
    "biogrid": "biogrid",
    "ec-code": "ec-code",
    "ec": "ec-code",
    "obo.go": "obo.go",
    "obo.chebi": "obo.chebi",
    "psi-mod": "obo.psi-mod",
    "mod": "obo.psi-mod",
    "obo.psi-mod": "obo.psi-mod",
    "ncit": "ncit",
    "mesh": "mesh",
    "hpo": "obo.hp",
    "hp": "obo.hp",
    "mondo": "mondo",
    "orphanet": "orphanet",
    "clinvar": "clinvar",
    "refseq": "refseq",
    "inchi": "inchi",
    "inchikey": "inchikey",
    "smiles": "smiles",
}

OUTPUT_DIR.mkdir(exist_ok=True)
TMP_DIR.mkdir(exist_ok=True)


# ══════════════════════════════════════════════════════════════════════════════
# COMPLEX-MEMBER NAMING (UniProt lookup)
# ══════════════════════════════════════════════════════════════════════════════
# UniProt accessions are 6 (or 10) chars, always starting with a letter
# (e.g. P01213, A8MTJ3, Q9UQM7). Reactome's "nested structure" notes also
# list plain numeric IDs for non-protein members (small molecules / other
# Reactome entities folded into the complex) — those are NOT UniProt and
# are shown using their raw ID since we have no reliable name source for them.
_UNIPROT_ACCESSION_RE = re.compile(
    r'^[OPQ][0-9][A-Z0-9]{3}[0-9](?:-\d+)?$|^[A-NR-Z][0-9][A-Z0-9]{3}[0-9](?:-\d+)?$'
)

_UNIPROT_NAME_CACHE = {}   # accession → short protein name, reused across runs


def _fetch_uniprot_names(accessions):
    """Best-effort batched UniProt accession → short protein name lookup.

    Never raises: on any network failure (offline machine, blocked domain,
    timeout, bad response) this silently falls back to returning the
    accession itself as its own "name", so a missing connection never
    breaks the conversion — it just means member boxes show accessions
    instead of protein names.
    """
    accessions = {a for a in accessions if a}
    to_fetch = sorted(a for a in accessions if a not in _UNIPROT_NAME_CACHE)
    if to_fetch:
        try:
            # UniProt REST supports OR-ing several accessions into one query,
            # so a whole complex (or the whole model) can be resolved in a
            # handful of requests rather than one round-trip per protein.
            BATCH = 50
            for i in range(0, len(to_fetch), BATCH):
                chunk = to_fetch[i:i + BATCH]
                query = " OR ".join(f"accession:{a}" for a in chunk)
                resp = requests.get(
                    "https://rest.uniprot.org/uniprotkb/search",
                    params={"query": query, "fields": "accession,protein_name",
                            "format": "tsv", "size": 500},
                    timeout=8,
                )
                if not resp.ok:
                    continue
                lines = resp.text.strip().splitlines()
                for line in lines[1:]:
                    parts = line.split('\t')
                    if len(parts) >= 2 and parts[0]:
                        # Trim long recommended names down to the primary
                        # short form, e.g. "Beta-arrestin-1 (Arrestin beta-1)"
                        # → "Beta-arrestin-1".
                        _UNIPROT_NAME_CACHE[parts[0].strip()] = (
                            parts[1].split(' (')[0].strip()
                        )
        except Exception:
            pass
    return {a: _UNIPROT_NAME_CACHE.get(a, a) for a in accessions}


def verify_jaxb():
    required = {"jaxb-api", "jaxb-impl", "jaxb-core", "activation"}
    if not JAXB_DIR.exists():
        print("[JAXB] Directory not found:", JAXB_DIR)
        return
    found = set()
    for jar in JAXB_DIR.glob("*.jar"):
        name = jar.name.lower()
        if "jaxb-api" in name:
            found.add("jaxb-api")
        elif "jaxb-impl" in name:
            found.add("jaxb-impl")
        elif "jaxb-core" in name:
            found.add("jaxb-core")
        elif "activation" in name:
            found.add("activation")
    missing = required - found
    if missing:
        print("[JAXB] Missing:")
        for m in sorted(missing):
            print("   -", m)
    else:
        print("[JAXB] All required JAXB components detected.")


# ── Java version detection ──────────────────────────────────────────────────
def get_java_major_version() -> int:
    """Return the major Java version (e.g., 8, 11, 17)."""
    try:
        output = subprocess.check_output(
            ["java", "-version"], stderr=subprocess.STDOUT, text=True
        )
    except (FileNotFoundError, subprocess.CalledProcessError):
        return 0
    match = re.search(r'version "(\d+)', output)
    if match:
        ver = int(match.group(1))
        if ver == 1:
            if "1.8" in output:
                return 8
            else:
                return ver
        return ver
    return 0


# ── Setup check ───────────────────────────────────────────────────────────────
def check_setup():
    errors = []
    try:
        java_info = subprocess.run(
            ["java", "-version"], capture_output=True, text=True, check=True
        )
        print("\n[Java Version]")
        print(java_info.stderr.strip())
        print()
    except (FileNotFoundError, subprocess.CalledProcessError):
        errors.append("Java not found. Install Java 8+ and add to PATH.")

    if not CD2SBGNML_JAR.exists():
        errors.append(f"Missing JAR: {CD2SBGNML_JAR}")

    if errors:
        print("[SETUP ERRORS]")
        for e in errors:
            print(f"  ✗ {e}")
        sys.exit(1)

    n_jaxb = len(list(JAXB_DIR.glob("*.jar"))) if JAXB_DIR.exists() else 0
    print(f"[JAXB] Found {n_jaxb} jar(s)")
    if JAXB_DIR.exists():
        for j in JAXB_DIR.glob("*.jar"):
            print(f"   - {j.name}")
    if n_jaxb < 4:
        print(
            f"  ⚠ Only {n_jaxb}/4 JAXB jars in jars/jaxb/ — "
            "SBGN may fail on Java 9+"
        )
    verify_jaxb()
    print("[Setup OK]")


def classpath() -> str:
    """Classpath for SBGN→CellDesigner step: cd2sbgnml + JAXB jars."""
    sep = ";" if sys.platform == "win32" else ":"
    jars = [str(CD2SBGNML_JAR)]
    if JAXB_DIR.exists():
        jars.extend(str(j) for j in JAXB_DIR.glob("*.jar"))
    return sep.join(jars)



# ══════════════════════════════════════════════════════════════════════════════
# POST-PROCESSING HELPERS (applied to ALL output files)
# ══════════════════════════════════════════════════════════════════════════════

def _fix_notes(text: str) -> str:
    """Wrap bare content inside <notes> with <body>...</body> as required by SBML L2V4."""
    def wrap(m):
        inner = m.group(1).strip()
        if not inner:
            return m.group(0)
        if re.match(r'<(?:html|body)\b', inner, re.IGNORECASE):
            return m.group(0)
        return (
            f'<notes><body xmlns="http://www.w3.org/1999/xhtml">'
            f'{inner}</body></notes>'
        )
    return re.sub(r"<notes>(.*?)</notes>", wrap, text, flags=re.DOTALL)


def _fix_compartment_sizes(text: str) -> str:
    """
    Remove spatialDimensions, add size="1", add units="volume",
    add sboTerm="SBO:0000290".
    The 'outside' attribute is deliberately PRESERVED — it encodes the
    compartment nesting hierarchy that CellDesigner uses for layout.
    """
    def fix_tag(m):
        tag = m.group(0)
        tag = re.sub(r'\s+spatialDimensions="[^"]*"', '', tag)
        # Do NOT strip outside= — it is needed for compartment nesting
        if 'size=' not in tag:
            tag = re.sub(r'(\s*/?>)', r' size="1"\1', tag, count=1)
        if 'units=' not in tag and 'size=' in tag:
            tag = re.sub(r'(\s*/?>)', r' units="volume"\1', tag, count=1)
        if 'sboTerm=' not in tag:
            tag = re.sub(r'(\s*/?>)', r' sboTerm="SBO:0000290"\1', tag, count=1)
        return tag
    return re.sub(r'<compartment\b[^>]*/?\s*>', fix_tag, text)


def _urn_from_db_and_id(db: str, eid: str) -> str:
    urn_db = IDENTIFIERS_TO_URN.get(db.lower(), db.lower())
    eid_encoded = eid.replace(":", "%3A")
    return f"urn:miriam:{urn_db}:{eid_encoded}"


_DIRECT_URL_PATTERNS = [
    # identifiers.org compact form (db:id)
    (
        re.compile(
            r'https?://identifiers\.org/'
            r'([^/:"\s]+)'
            r':'
            r'([^"\s]+)'
        ),
        None,
        None,
    ),
    # identifiers.org slash form (db/id)
    (
        re.compile(
            r'https?://identifiers\.org/'
            r'([^/:"\s]+)'
            r'/'
            r'([^"\s]+)'
        ),
        None,
        None,
    ),
    # PubMed
    (
        re.compile(r'https?://(?:www\.)?ncbi\.nlm\.nih\.gov/pubmed/(\d+)'),
        "pubmed",
        1,
    ),
    (
        re.compile(r'https?://pubmed\.ncbi\.nlm\.nih\.gov/(\d+)/?'),
        "pubmed",
        1,
    ),
    # UniProt
    (
        re.compile(r'https?://(?:www\.)?uniprot\.org/uniprot/([\w\-]+)'),
        "uniprot",
        1,
    ),
    # Reactome
    (
        re.compile(r'https?://(?:www\.)?reactome\.org/content/detail/(R-[A-Z]+-\d+)'),
        "reactome",
        1,
    ),
    (
        re.compile(
            r'https?://(?:www\.)?reactome\.org/PathwayBrowser/#/(R-[A-Z]+-\d+)'
        ),
        "reactome",
        1,
    ),
    # ChEBI
    (
        re.compile(
            r'https?://(?:www\.)?ebi\.ac\.uk/chebi/searchId\.do\?chebiId=(CHEBI:\d+)'
        ),
        "obo.chebi",
        1,
    ),
    # GO
    (
        re.compile(r'https?://(?:www\.)?ebi\.ac\.uk/QuickGO/term/(GO:\d+)'),
        "obo.go",
        1,
    ),
    (
        re.compile(r'https?://amigo\.geneontology\.org/amigo/term/(GO:\d+)'),
        "obo.go",
        1,
    ),
    # PSI-MOD
    (
        re.compile(
            r'https?://(?:www\.)?ebi\.ac\.uk/ols\d*/ontologies/mod/terms\?obo_id=(MOD:\d+)'
        ),
        "obo.psi-mod",
        1,
    ),
    # Ensembl
    (
        re.compile(r'https?://(?:www\.)?ensembl\.org/id/(\w+)'),
        "ensembl",
        1,
    ),
    # KEGG
    (
        re.compile(r'https?://(?:www\.)?genome\.jp/dbget-bin/www_bget\?cpd:(C\d+)'),
        "kegg.compound",
        1,
    ),
    (
        re.compile(r'https?://(?:www\.)?genome\.jp/dbget-bin/www_bget\?rn:(R\d+)'),
        "kegg.reaction",
        1,
    ),
]


def _fix_miriam_annotations(text: str) -> str:
    converted = 0

    def replace_url(m):
        nonlocal converted
        full_attr = m.group(0)
        url = m.group(1)
        for pattern, fixed_db, id_group in _DIRECT_URL_PATTERNS:
            pm = pattern.fullmatch(url)
            if pm is None:
                continue
            if fixed_db is None:
                db = pm.group(1).lower()
                eid = pm.group(2)
            else:
                db = fixed_db
                eid = pm.group(id_group)
            urn = _urn_from_db_and_id(db, eid)
            converted += 1
            return f'rdf:resource="{urn}"'
        return full_attr

    result = re.sub(r'rdf:resource="(https?://[^"]+)"', replace_url, text)
    if converted:
        print(f"    MIRIAM: converted {converted} URL(s) to urn:miriam: format")
    return result


def _strip_compartment_from_species_names(text: str) -> str:
    def strip_name_attr(nm):
        val = nm.group(1)
        cleaned = re.sub(r'\s*\[[^\]]+\]\s*$', '', val).strip()
        return f'name="{cleaned}"'
    def fix_species_tag(m):
        return re.sub(r'\bname="([^"]*)"', strip_name_attr, m.group(0))
    result = re.sub(r'<species\b[^>]*/?>', fix_species_tag, text, flags=re.DOTALL)
    if result != text:
        changed = sum(1 for a, b in zip(
            re.findall(r'<species\b[^>]*/?>', text, flags=re.DOTALL),
            re.findall(r'<species\b[^>]*/?>', result, flags=re.DOTALL)
        ) if a != b)
        if changed:
            print(f"    Species names: stripped compartment suffix from {changed} species")
    return result


def _has_celldesigner_extension(xml_path: Path) -> bool:
    try:
        tree = etree.parse(str(xml_path))
        root = tree.getroot()
        ns_cd = "http://www.sbml.org/2001/ns/celldesigner"
        for elem in root.iter():
            if elem.tag == f"{{{ns_cd}}}extension":
                return True
        return False
    except Exception:
        return False


def _is_broken_cd_output(xml_path: Path) -> bool:
    try:
        NS_CD   = "http://www.sbml.org/2001/ns/celldesigner"
        NS_SBML = "http://www.sbml.org/sbml/level2/version4"
        tree  = etree.parse(str(xml_path))
        root  = tree.getroot()
        model = root.find(f'.//{{{NS_SBML}}}model')
        if model is None:
            return False
        comps = model.findall(f'.//{{{NS_SBML}}}compartment')
        if len(comps) == 1 and comps[0].get('id') == 'default':
            return True
        sa_list = root.find(f'.//{{{NS_CD}}}listOfSpeciesAliases')
        if sa_list is not None and len(list(sa_list)) > 0:
            zero = sum(
                1 for sa in sa_list
                if (lambda b: b is not None and b.get('w', '1') in ('0', '0.0'))(
                    sa.find(f'{{{NS_CD}}}bounds'))
            )
            if zero == len(list(sa_list)):
                return True
        return False
    except Exception:
        return False


def _rebuild_cd_from_sbml(broken_cd_path: Path, sbml_source: Path):
    import tempfile, shutil
    sbml_text = sbml_source.read_text(encoding='utf-8')
    sbml_text = _fix_notes(sbml_text)
    sbml_text = _fix_compartment_sizes(sbml_text)
    sbml_text = _fix_miriam_annotations(sbml_text)
    sbml_text = _strip_compartment_from_species_names(sbml_text)
    with tempfile.NamedTemporaryFile(suffix='.xml', delete=False,
                                     mode='w', encoding='utf-8') as tf:
        tf.write(sbml_text)
        tmp_path = Path(tf.name)
    try:
        _add_celldesigner_annotations(tmp_path)
        shutil.copy2(str(tmp_path), str(broken_cd_path))
        print(f"    Rebuilt CD annotations from SBML source ✓")
    finally:
        tmp_path.unlink(missing_ok=True)


def _patch_cd_names_inplace(xml_path: Path):
    """Patch missing 'name' attributes on jar-generated CellDesigner alias elements.
    The cd2sbgnml jar omits the 'name' attribute on speciesAlias and
    complexSpeciesAlias elements, causing CellDesigner to render blank boxes.
    This function adds the name from the corresponding SBML <species> element.
    """
    NS_CD   = "http://www.sbml.org/2001/ns/celldesigner"
    NS_SBML = "http://www.sbml.org/sbml/level2/version4"
    try:
        parser = etree.XMLParser(remove_blank_text=True)
        tree   = etree.parse(str(xml_path), parser)
        root   = tree.getroot()
    except Exception as e:
        print(f"    _patch_cd_names_inplace: parse error: {e}"); return

    # Build sid→name and cid→name from SBML declarations
    sid_to_name = {}
    for sp in root.iter(f"{{{NS_SBML}}}species"):
        sid  = sp.get("id")
        name = sp.get("name") or sid
        if sid:
            cleaned = re.sub(r"\s*\[[^\]]+\]\s*$", "", name).strip()
            sid_to_name[sid] = cleaned or sid

    cid_to_name = {}
    for comp in root.iter(f"{{{NS_SBML}}}compartment"):
        cid  = comp.get("id")
        name = comp.get("name") or cid
        if cid:
            cid_to_name[cid] = name

    changed = 0
    for tag in (f"{{{NS_CD}}}speciesAlias", f"{{{NS_CD}}}complexSpeciesAlias"):
        for alias in root.iter(tag):
            if not alias.get("name"):
                sid  = alias.get("species", "")
                alias.set("name", sid_to_name.get(sid, sid))
                changed += 1

    for ca in root.iter(f"{{{NS_CD}}}compartmentAlias"):
        if not ca.get("name"):
            cid  = ca.get("compartment", "")
            ca.set("name", cid_to_name.get(cid, cid))
            changed += 1

    if changed:
        tree.write(str(xml_path), xml_declaration=True, encoding="UTF-8", pretty_print=True)
        print(f"    Patched {changed} missing name attribute(s) in CD output.")
    else:
        print(f"    All node names already present.")


def postprocess(output_path: Path, source_path: Path = None, layout_pkg: dict = None):
    """Apply text-level fixes then build CellDesigner annotations if not already present."""
    # If the jar already produced a full CD file (e.g. for SBGN input), apply
    # name-patching only — we never silently skip it, because the jar omits
    # the 'name' attribute on speciesAlias elements.
    if _has_celldesigner_extension(output_path):
        _patch_cd_names_inplace(output_path)
        return

    # For plain SBML L2V4 output (our direct SBML path), apply text fixes
    # then build the full CellDesigner annotation block in Python.
    text = output_path.read_text(encoding="utf-8")
    original = text
    text = _fix_notes(text)
    text = _fix_compartment_sizes(text)
    text = _fix_miriam_annotations(text)
    text = _strip_compartment_from_species_names(text)
    if text != original:
        output_path.write_text(text, encoding="utf-8")
    try:
        tree = etree.parse(str(output_path))
        root = tree.getroot()
        if root.tag.endswith('sbml'):
            _add_celldesigner_annotations(output_path, source_path=source_path,
                                          layout_pkg=layout_pkg)
    except Exception as e:
        print(f"    Skipping CellDesigner annotation addition: {e}")


# =============================================================================
#  SBML Level 3 "layout" package extractor
# =============================================================================
# CRITICAL: Reactome does NOT embed CellDesigner XML in its SBML exports.
# It ships coordinates via the *standard* SBML L3 Layout package
# (xmlns:layout=".../layout/version1"): <layout:listOfLayouts> with
# compartmentGlyph / speciesGlyph / reactionGlyph elements, each carrying a
# real curated boundingBox, plus per-reaction <layout:curve> line segments.
#
# Species that are shared across many reactions (ATP, ADP, H2O, Ca2+, ...)
# get MULTIPLE speciesGlyphs pointing at the same species id — Reactome's
# own layout already draws them once per cluster of reactions, which is
# exactly the "hub duplication" behaviour Minerva's output shows and this
# pipeline was missing entirely.
#
# `sbml_to_celldesigner()` used to strip the "layout" package (along with
# render/comp/fbc/...) before any of this data was ever read, so all of it
# — 1:1 hub duplication, real reaction curve points, real compartment
# nesting including degenerate 1x1 membrane placeholders — was discarded
# before the CellDesigner-annotation step even started. This function reads
# it straight from the *original* file, before that stripping happens.
def _extract_sbml_layout_package(raw_sbml_path):
    """Parse <layout:listOfLayouts> from the original SBML file.
    Returns None if the file has no usable Layout package, otherwise a dict:
        comp_glyphs    : {glyph_id: (compartment_id, x, y, w, h)}
        species_glyphs : [(glyph_id, species_id, x, y, w, h), ...]
        sid_glyph_map  : {species_id: [glyph_id, ...]}
        glyph_bounds   : {glyph_id: (x, y, w, h)}
        glyph_species  : {glyph_id: species_id}
        rxn_glyphs     : {reaction_id: {'curve': [(x,y),...],
                                        'refs': [{'glyph', 'species', 'curve'}]}}
        canvas_w, canvas_h
    """
    NS_LAYOUT = "http://www.sbml.org/sbml/level3/version1/layout/version1"
    L = lambda tag: f'{{{NS_LAYOUT}}}{tag}'

    try:
        tree = etree.parse(str(raw_sbml_path))
    except Exception:
        return None
    root = tree.getroot()

    layouts = root.findall(f'.//{L("layout")}')
    if not layouts:
        return None
    layout_el = layouts[0]

    def _bbox(el):
        bb = el.find(L('boundingBox'))
        if bb is None:
            return None
        pos = bb.find(L('position'))
        dim = bb.find(L('dimensions'))
        if pos is None or dim is None:
            return None
        try:
            return (float(pos.get(L('x'), 0)), float(pos.get(L('y'), 0)),
                    float(dim.get(L('width'), 0)), float(dim.get(L('height'), 0)))
        except (TypeError, ValueError):
            return None

    def _curve_points(el):
        curve = el.find(L('curve'))
        if curve is None:
            return []
        segs = curve.find(L('listOfCurveSegments'))
        if segs is None:
            return []
        pts = []
        for seg in segs:
            start = seg.find(L('start'))
            end = seg.find(L('end'))
            try:
                if start is not None:
                    pts.append((float(start.get(L('x'))), float(start.get(L('y')))))
                if end is not None:
                    pts.append((float(end.get(L('x'))), float(end.get(L('y')))))
            except (TypeError, ValueError):
                continue
        dedup = []
        for p in pts:
            if not dedup or dedup[-1] != p:
                dedup.append(p)
        return dedup

    comp_glyphs = {}
    lst = layout_el.find(L('listOfCompartmentGlyphs'))
    if lst is not None:
        for cg in lst:
            gid, cid = cg.get(L('id')), cg.get(L('compartment'))
            bb = _bbox(cg)
            if gid and cid and bb:
                comp_glyphs[gid] = (cid,) + bb

    species_glyphs = []
    sid_glyph_map = defaultdict(list)
    glyph_bounds = {}
    glyph_species = {}
    lst = layout_el.find(L('listOfSpeciesGlyphs'))
    if lst is not None:
        for sg in lst:
            gid, sid = sg.get(L('id')), sg.get(L('species'))
            bb = _bbox(sg)
            if gid and sid and bb:
                species_glyphs.append((gid, sid) + bb)
                sid_glyph_map[sid].append(gid)
                glyph_bounds[gid] = bb
                glyph_species[gid] = sid

    if not species_glyphs:
        return None

    rxn_glyphs = {}
    lst = layout_el.find(L('listOfReactionGlyphs'))
    if lst is not None:
        for rg in lst:
            rid = rg.get(L('reaction'))
            if not rid:
                continue
            entry = {'curve': _curve_points(rg), 'refs': [], 'hub_bbox': _bbox(rg)}
            srg_list = rg.find(L('listOfSpeciesReferenceGlyphs'))
            if srg_list is not None:
                for srg in srg_list:
                    sg_id = srg.get(L('speciesGlyph'))
                    role = srg.get(L('role'))
                    if not role:
                        # Reactome's own JSBML export doesn't set the optional
                        # role= attribute, but encodes it in the glyph id
                        # instead (e.g. "layout_1_substrate_0",
                        # "layout_1_substrate_1", "layout_1_product_0"). The
                        # "_0" suffix is the PRIMARY link that Reactome routed
                        # through the reaction's own hub/process-box curve;
                        # "_1", "_2", ... are side branches. This ordering is
                        # NOT the same as core SBML's <listOfReactants> order
                        # (confirmed by direct inspection — they can and do
                        # differ), so it must be read from here, not guessed
                        # from core-SBML XML order.
                        low = (srg.get(L('id')) or '').lower()
                        if 'substrate' in low:
                            role = 'SUBSTRATE'
                        elif 'product' in low:
                            role = 'PRODUCT'
                        elif 'activator' in low:
                            role = 'ACTIVATOR'
                        elif 'inhibitor' in low:
                            role = 'INHIBITOR'
                        elif 'modifier' in low:
                            role = 'MODIFIER'
                    entry['refs'].append({
                        'glyph': sg_id,
                        'species': glyph_species.get(sg_id),
                        'curve': _curve_points(srg),
                        'role': role,
                    })
            rxn_glyphs[rid] = entry

    dims = layout_el.find(L('dimensions'))
    canvas_w = float(dims.get(L('width'), 0)) if dims is not None else 0
    canvas_h = float(dims.get(L('height'), 0)) if dims is not None else 0
    if not canvas_w or not canvas_h:
        max_x = max((x + w for _, _, x, y, w, h in species_glyphs), default=1600)
        max_y = max((y + h for _, _, x, y, w, h in species_glyphs), default=1200)
        canvas_w = canvas_w or (max_x + 100)
        canvas_h = canvas_h or (max_y + 100)

    return {
        'comp_glyphs': comp_glyphs,
        'species_glyphs': species_glyphs,
        'sid_glyph_map': dict(sid_glyph_map),
        'glyph_bounds': glyph_bounds,
        'glyph_species': glyph_species,
        'rxn_glyphs': rxn_glyphs,
        'canvas_w': canvas_w,
        'canvas_h': canvas_h,
    }


# =============================================================================
#  ENHANCED CellDesigner annotation adder with name attributes
# =============================================================================
def _add_celldesigner_annotations(xml_path: Path, source_path: Path = None,
                                  layout_pkg: dict = None):
    """
    Add CellDesigner visual extensions to a plain SBML L2V4 file.
    If source_path is provided and contains pre-existing CellDesigner layout
    bounds (e.g. Reactome SBML which embeds CellDesigner internally), those
    curated coordinates are used directly instead of the grid layout algorithm.
    """
    NS_CD   = "http://www.sbml.org/2001/ns/celldesigner"
    NS_SBML = "http://www.sbml.org/sbml/level2/version4"

    # ── Node sizing (hoisted up so every branch — the layout_pkg path, the
    # matched-source-layout path, and the grid-layout fallback — can all call
    # it. It was previously defined only much further down, after the first
    # two branches already called it as a fallback for unmatched species,
    # which was a latent NameError whenever that fallback actually fired.
    def node_size(name: str, cls: str):
        n = len(name)
        if cls == 'COMPLEX':
            w = min(180, max(110, n * 5 + 40))
            h = 56 if n > 40 else 40
        elif cls == 'SIMPLE_MOLECULE':
            w = min(130, max(40, n * 7 + 10))
            h = 30
        else:
            w = min(170, max(50, n * 7 + 10))
            h = 28
        return w, h

    # Fill colours by CellDesigner class — used for BOTH the layout-driven
    # alias writer below and the grid-layout fallback further down. Was
    # previously only defined near the fallback branch, so every species
    # alias in the (far more common) real-layout branch rendered with the
    # literal 'FFCCFFCC' green regardless of its actual class.
    CD_CLASS_COLOUR = {
        'PROTEIN':         'FFCCFFCC',
        'GENE':            'FFCCFFCC',
        'RNA':             'FFCCFFCC',
        'COMPLEX':         'FFF7F7F7',
        'SIMPLE_MOLECULE': 'FFCCFF66',
        'DEGRADED':        'FFCCCCCC',
        'PHENOTYPE':       'FFFFCCCC',
        'RECEPTOR':        'FFCCFFCC',
        'ION_CHANNEL':     'FFCCFFCC',
        'DRUG':            'FFCCCCFF',
        'UNKNOWN':         'FFCCCCCC',
    }

    CD_TYPE_TO_SBOTERM = {
        "ANTISENSE_RNA":    "SBO:0000334",
        "COMPLEX":          "SBO:0000253",
        "DEGRADED":         "SBO:0000291",
        "DRUG":             "SBO:0000298",
        "GENE":             "SBO:0000243",
        "PHENOTYPE":        "SBO:0000358",
        "PROTEIN":          "SBO:0000252",
        "RECEPTOR":         "SBO:0000244",
        "RNA":              "SBO:0000278",
        "SIMPLE_MOLECULE":  "SBO:0000247",
        "UNKNOWN":          "SBO:0000285",
    }

    parser = etree.XMLParser(remove_blank_text=True)
    tree   = etree.parse(str(xml_path), parser)
    root   = tree.getroot()

    if not root.tag.endswith('sbml'):
        print("    Not an SBML file – skipping"); return

    model = root.find('.//sbml:model', namespaces={'sbml': NS_SBML})
    if model is None:
        print("    No <model> found – skipping"); return

    cd = lambda name: etree.QName(NS_CD, name)

    # ── helpers ──────────────────────────────────────────────────────────────
    def _is_hypothetical_set(sp_elem):
        """True for Reactome 'DefinedSet' / 'CandidateSet' species — a list of
        ALTERNATIVE entities ('any of which can perform the given function'),
        as opposed to a real Complex (an AND-combination of literal parts).
        CellDesigner/Minerva render these with a dashed border via
        <celldesigner:hypothetical>true</celldesigner:hypothetical>. Reactome's
        exporter marks them with sboTerm SBO:0000289 (functional entity /
        candidate set) — checked first — with the <notes> wording as a
        fallback for sources that omit the sboTerm.
        """
        if sp_elem.get('sboTerm', '') == 'SBO:0000289':
            return True
        notes = sp_elem.find(f'{{{NS_SBML}}}notes')
        if notes is not None:
            txt = ' '.join(notes.itertext())
            if 'Reactome DefinedSet' in txt or 'Reactome CandidateSet' in txt:
                return True
        return False

    def get_annotation_uris(elem):
        uris = []
        for li in elem.findall('.//{http://www.w3.org/1999/02/22-rdf-syntax-ns#}li'):
            res = li.get('{http://www.w3.org/1999/02/22-rdf-syntax-ns#}resource')
            if res:
                uris.append(res)
        return uris

    def get_has_part_uris(elem):
        uris = set()
        NS_BQ  = "http://biomodels.net/biology-qualifiers/"
        NS_RDF = "http://www.w3.org/1999/02/22-rdf-syntax-ns#"
        for bag in elem.findall(f'.//{{{NS_BQ}}}hasPart/{{{NS_RDF}}}Bag'):
            for li in bag.findall(f'{{{NS_RDF}}}li'):
                res = li.get(f'{{{NS_RDF}}}resource')
                if res:
                    uris.add(res)
        return uris

    def _ensure_annot(elem):
        annot = elem.find('./sbml:annotation', namespaces={'sbml': NS_SBML})
        if annot is None:
            annot = etree.SubElement(elem, 'annotation')
        return annot

    def _remove_cd_ext(annot):
        for old in annot.findall(f'{{{NS_CD}}}extension'):
            annot.remove(old)

    def _strip_model_dc_creator(annot):
        """Remove only the model-level dc:creator block from a copied-over
        rdf:RDF annotation. Minerva fails to import CellDesigner files that
        carry this element, so it's dropped while everything else in the
        RDF — MIRIAM bqbiol:is / bqbiol:isDescribedBy, dcterms:created /
        dcterms:modified, and any Reactome/PubMed identifiers — is left
        exactly as-is.
        """
        _NS_RDF = "http://www.w3.org/1999/02/22-rdf-syntax-ns#"
        _NS_DC  = "http://purl.org/dc/elements/1.1/"
        for creator in annot.findall(f'.//{{{_NS_DC}}}creator'):
            parent = creator.getparent()
            if parent is not None:
                parent.remove(creator)

    def _parse_complex_composition(sp_elem, has_part_uris):
        """Return [(identifier, count, is_uniprot), ...] describing what a
        COMPLEX species is actually built from, so the diagram can show its
        constituent proteins nested inside the complex box instead of just
        a single opaque box.

        Reactome-derived SBML embeds the real, stoichiometry-aware
        composition as plain text in <notes>, e.g.:
            "... Reactomes nested structure for this complex:
             (P01213, 2xP01189, P35372) ..."
        which we prefer since it's the only place copy-number ("2x") shows
        up. When that text isn't present (non-Reactome sources), we fall
        back to the unique accessions in the <bqbiol:hasPart> RDF bag with
        an assumed count of 1 each (no stoichiometry information there).
        """
        notes = sp_elem.find(f'{{{NS_SBML}}}notes')
        if notes is not None:
            txt = ' '.join(notes.itertext())
            m = re.search(r'nested structure for this complex:\s*\(([^)]*)\)', txt)
            if m:
                out = []
                for part in m.group(1).split(','):
                    part = part.strip()
                    if not part:
                        continue
                    mm = re.match(r'^(\d+)x(.+)$', part)
                    count, ident = (int(mm.group(1)), mm.group(2).strip()) if mm else (1, part)
                    out.append((ident, count, bool(_UNIPROT_ACCESSION_RE.match(ident))))
                if out:
                    return out
        out = []
        for u in has_part_uris:
            ident = u.rsplit(':', 1)[-1]
            out.append((ident, 1, 'uniprot' in u))
        return out

    # ── 1. Species classification ─────────────────────────────────────────────
    species_list = model.findall('.//sbml:species', namespaces={'sbml': NS_SBML})
    species_classes  = {}   # sid → CD class string
    species_to_ref   = {}   # sid → (ref_element_tag, ref_id)
    ref_counter      = {'PROTEIN': 0, 'GENE': 0, 'RNA': 0}
    ref_ids          = {}   # sid → ref_id string
    complex_composition = {}   # sid → [(identifier, count, is_uniprot), ...]

    # ── Small-molecule keyword sets ──────────────────────────────────────────
    # Names or name-fragments that reliably identify a SIMPLE_MOLECULE even
    # when the species also carries a UniProt cross-reference (some databases
    # annotate cofactors / ions with protein IDs by mistake, or a ligand entry
    # happens to share an accession with a protein isoform).
    SMALL_MOL_EXACT = {
        # Adenine nucleotides
        'atp', 'adp', 'amp', 'atp4-', 'adp3-', 'amp2-',
        # Guanine nucleotides
        'gtp', 'gdp', 'gmp', 'gtp4-', 'gdp3-',
        # Other nucleotides
        'ctp', 'cdp', 'cmp', 'utp', 'udp', 'ump',
        'nad+', 'nadh', 'nadp+', 'nadph', 'nad', 'nadp',
        'fad', 'fadh2', 'fmn', 'fmnh2',
        # Phosphate / energy carriers
        'pi', 'ppi', 'h2o', 'co2', 'o2', 'h+', 'h2o2',
        'acetyl-coa', 'coa', 'coenzyme a',
        # Common ions & metals
        'ca2+', 'mg2+', 'zn2+', 'fe2+', 'fe3+', 'na+', 'k+', 'cl-',
        # Sugars / lipids keywords handled by prefix match below
    }
    SMALL_MOL_PREFIXES = (
        'phospho', 'acetyl', 'methyl', 'ubiquitin',  # NOTE: ubiquitin itself IS a protein,
        # but "ubiquitin" prefix words like "ubiquitinated" are caught elsewhere
    )
    # SBO terms that unambiguously mark a simple chemical (drug, ion, simple molecule)
    SIMPLE_MOL_SBO = {
        'SBO:0000247',  # simple chemical
        'SBO:0000299',  # hydroxylic acid
        'SBO:0000298',  # drug
        'SBO:0000327',  # cofactor
        'SBO:0000326',  # coenzyme
        'SBO:0000296',  # ribonucleotide
        'SBO:0000295',  # ATP
        'SBO:0000294',  # deoxyribonucleotide
    }
    # SBO terms that unambiguously mark a macromolecule / gene product
    PROTEIN_SBO  = {'SBO:0000252', 'SBO:0000244', 'SBO:0000245'}
    GENE_SBO     = {'SBO:0000243'}
    RNA_SBO      = {'SBO:0000278', 'SBO:0000334'}
    COMPLEX_SBO  = {'SBO:0000253'}
    # Reactome DefinedSet / CandidateSet ("functional entity pool", any of
    # several alternative entities). These aren't a molecular complex in the
    # strict AND-of-parts sense, but Reactome/Minerva still render them as
    # CellDesigner COMPLEX class (gray, dashed border via 'hypothetical'),
    # regardless of how many alternatives are listed — a single-member set
    # gets this too, so hasPart count alone is NOT a reliable signal here.
    SET_SBO      = {'SBO:0000289'}

    def _is_small_molecule(sp_elem, uris, name):
        """Return True when the species should be SIMPLE_MOLECULE regardless of
        what annotation URIs are present."""
        nm = name.strip().lower()
        # Exact match (handles ATP, ADP, Pi, etc.)
        if nm in SMALL_MOL_EXACT:
            return True
        # SBO term on the species element itself
        sbo = sp_elem.get('sboTerm', '')
        if sbo in SIMPLE_MOL_SBO:
            return True
        # ChEBI or HMDB or PubChem → definitely a chemical
        if any('obo.chebi' in u or 'chebi' in u.lower()
               or 'hmdb' in u or 'pubchem' in u
               or 'kegg.compound' in u or 'kegg.drug' in u
               for u in uris):
            return True
        # Reactome uses R-ALL-* IDs for small molecules / ions
        if any('reactome' in u and ':R-ALL-' in u for u in uris):
            return True
        return False

    def _is_macromolecule(sp_elem, uris, name):
        """Return True only when the species is clearly a protein/gene product
        and NOT simultaneously a small molecule."""
        sbo = sp_elem.get('sboTerm', '')
        if sbo in PROTEIN_SBO:
            return True
        # UniProt reference is a strong protein signal — but only trust it when
        # the name does NOT look like a small molecule.
        if any('uniprot' in u for u in uris):
            nm = name.strip().lower()
            if nm not in SMALL_MOL_EXACT and sbo not in SIMPLE_MOL_SBO:
                return True
        return False

    for sp in species_list:
        sid  = sp.get('id')
        name = sp.get('name', '')
        uris = get_annotation_uris(sp)
        sbo  = sp.get('sboTerm', '')

        uniprot_uris = [u for u in uris if 'uniprot' in u]
        has_parts    = get_has_part_uris(sp)

        ref_type = None
        prefix   = None

        # ── Priority 1: COMPLEX ───────────────────────────────────────────────
        # hasPart with ≥2 members, or multiple UniProts, or a colon in the name
        # (e.g. "TP53:MDM2"), or explicit SBO complex term.
        is_complex = (
            len(has_parts) >= 2
            or len(uniprot_uris) > 1
            or (':' in name and not name.strip().lower().endswith('2+'))  # exclude ions like Ca2+
            or sbo in COMPLEX_SBO
            or sbo in SET_SBO
        )
        if is_complex:
            cls = 'COMPLEX'
            complex_composition[sid] = _parse_complex_composition(sp, has_parts)

        # ── Priority 2: Explicit small-molecule signals (beat UniProt) ────────
        elif _is_small_molecule(sp, uris, name):
            cls = 'SIMPLE_MOLECULE'

        # ── Priority 3: RNA / miRNA ───────────────────────────────────────────
        elif (any('mirbase' in u for u in uris)
              or sbo in RNA_SBO
              or 'mrna' in name.lower()
              or name.lower().startswith('mir-')
              or name.lower().startswith('mirna')):
            cls = 'RNA';  ref_type = 'rnaReference'; prefix = 'r'

        # ── Priority 4: Gene ──────────────────────────────────────────────────
        elif (sbo in GENE_SBO
              or any('ncbigene' in u or 'hgnc' in u or 'ensembl' in u for u in uris)):
            cls = 'GENE'; ref_type = 'geneReference'; prefix = 'g'

        # ── Priority 5: Protein (UniProt present, name not a small molecule) ──
        elif _is_macromolecule(sp, uris, name):
            cls = 'PROTEIN'; ref_type = 'proteinReference'; prefix = 'p'

        # ── Priority 6: Special visual classes ───────────────────────────────
        elif 'degraded' in name.lower():
            cls = 'DEGRADED'
        elif any(kw in name.lower() for kw in ('phenotype', 'ups')):
            cls = 'PHENOTYPE'

        # ── Priority 7: Default — treat as simple molecule ───────────────────
        # Anything without a clear macromolecule signal is safer as a small
        # molecule than as a protein (fewer false positives in the diagram).
        else:
            cls = 'SIMPLE_MOLECULE'

        species_classes[sid] = cls

        if ref_type:
            n = ref_counter[cls]
            ref_counter[cls] += 1
            rid = f'{prefix}_{n}'
            species_to_ref[sid] = (ref_type, rid)
            ref_ids[sid] = rid

        if not sp.get('sboTerm'):
            sbo = CD_TYPE_TO_SBOTERM.get(cls)
            if sbo:
                sp.set('sboTerm', sbo)

    # ── 1b. Resolve complex-member names + shared state for nested boxes ─────
    # One batched UniProt lookup for every accession referenced by any
    # complex in the model, instead of one request per complex.
    _all_member_uniprot_ids = {
        ident for comp in complex_composition.values()
        for ident, _count, is_up in comp if is_up
    }
    uniprot_names = (_fetch_uniprot_names(_all_member_uniprot_ids)
                      if _all_member_uniprot_ids else {})
    # accession/identifier → shared celldesigner:protein id (reused whenever
    # the same protein appears inside more than one complex).
    member_protein_ref_ids = {}
    # running id counter for celldesigner:listOfIncludedSpecies entries
    included_species_counter = [0]

    def _complex_member_instances(sid):
        """Expand a complex's (identifier, count, is_uniprot) composition
        into one (identifier, label, cls) entry per physical copy, e.g. a
        '2xP01189' entry becomes two separate boxes — matching Reactome's
        own stoichiometry.

        Only UniProt-identified members are shown nested inside the complex
        box. Non-UniProt entries in Reactome's composition list (ChEBI
        numeric ids for small molecules/cofactors folded into the complex,
        e.g. Ca2+ or a lipid) are skipped entirely — we have no reliable
        name for them and they aren't proteins, so surfacing them nested
        inside a protein complex box is more confusing than useful.
        """
        comp = complex_composition.get(sid)
        if not comp:
            return []
        out = []
        for ident, count, is_up in comp:
            if not (is_up or _UNIPROT_ACCESSION_RE.match(ident)):
                continue
            label = uniprot_names.get(ident, ident)
            for _ in range(max(1, count)):
                out.append((ident, label, 'PROTEIN'))
        return out

    # Only expand nesting for complexes small enough that the enlarged box
    # stays close to Reactome's original curated footprint. Reactome's own
    # layout positions assume small opaque boxes tightly packed against
    # their neighbours — a complex with many subunits (G-protein trimers,
    # PKA holoenzyme regulatory complexes, CaMKII dodecamers, ...) would
    # balloon into a box several times its curated size with nothing to
    # push neighbouring nodes out of the way, producing exactly the
    # cross-hatched overlap mess this was meant to avoid. Minerva itself
    # only ever nests a single 1-member complex in this entire pathway and
    # leaves all 64 other complexes as plain boxes — that's the ceiling
    # we're matching here, just slightly more permissive.
    MAX_NESTED_MEMBERS = 4

    def _complex_box_min_size(n):
        """Minimum (w, h) a complex box needs to fit n member sub-boxes in
        a compact grid, leaving room at the top for the complex's own name."""
        if n <= 0 or n > MAX_NESTED_MEMBERS:
            return 0, 0
        PAD, GAP, MEMBER_W, MEMBER_H = 8, 6, 78, 30
        cols = max(1, min(4, round(n ** 0.5)))
        rows = -(-n // cols)
        needed_w = cols * MEMBER_W + (cols + 1) * GAP + 2 * PAD
        needed_h = rows * MEMBER_H + (rows + 1) * GAP + 2 * PAD + 16
        return needed_w, needed_h

    def _complex_sizing(sid):
        """Single source of truth for "does THIS occurrence of sid get the
        enlarged, member-filled box?" — used both to size the alias and to
        decide whether to call _emit_complex_members for it.

        FIX: box enlargement used to be computed independently at every call
        site, for every alias/instance of a complex, while _emit_complex_members
        only ever nests members into the first instance it's called on (see
        the FIX note inside that function for why repeats are intentionally
        left un-nested). Because the two decisions weren't shared, repeat
        instances of the same complex were enlarged to fit N member boxes but
        then never had those boxes drawn inside them — producing large empty
        complex rectangles in the diagram. Deciding "is this the first
        instance" exactly once here, and having both sizing and nesting key
        off that same answer, keeps them in sync: an instance only grows if
        it's also the one that will get members drawn inside it.

        Complexes with more than MAX_NESTED_MEMBERS members are left fully
        opaque, same as the original <=4-members-only rule.

        Returns (min_w, min_h, should_nest).
        """
        if sid in _nested_sid_seen:
            return 0, 0, False
        n = len(_complex_member_instances(sid))
        if n == 0 or n > MAX_NESTED_MEMBERS:
            return 0, 0, False
        _nested_sid_seen.add(sid)
        min_w, min_h = _complex_box_min_size(n)
        return min_w, min_h, True

    # sid -> list of incl_id strings already declared for this complex
    # species' members (in the same order _complex_member_instances(sid)
    # returns them). See the FIX note inside _emit_complex_members below.
    _complex_incl_cache = {}
    # sids that have already had their members nested into one instance —
    # see the FIX note inside _emit_complex_members for why repeat
    # instances of the same complex are deliberately left un-nested.
    _nested_sid_seen = set()

    def _emit_complex_members(csa_alias_id, sid, x, y, w, h, sa_list, incl_list, prot_list):
        """Draw each constituent protein/small-molecule of a COMPLEX species
        as its own nested box inside the parent complex's box, using
        CellDesigner's includedSpecies + speciesAlias[complexSpeciesAlias=...]
        mechanism (mirrors what CellDesigner itself writes — see the
        s1/s2/s3 reference example). `x, y, w, h` are the parent alias's own
        (already-finalized, i.e. post `_complex_box_min_size`) bounds.

        Complexes above MAX_NESTED_MEMBERS are intentionally left as opaque
        boxes (no-op here) — see the comment on MAX_NESTED_MEMBERS above.
        """
        # FIX: when the SAME complex species is drawn more than once in the
        # diagram (e.g. it participates in several reactions), earlier code
        # reused the same <celldesigner:species> (incl_N) declarations for
        # every repeat instance, attaching a nested <speciesAlias> child to
        # EACH complexSpeciesAlias parent that all point at the identical
        # incl_N species= value. That's an untested combination — CellDesigner
        # itself throws a NullPointerException deep inside
        # ComplexSpeciesAlias.changeComplexView (via the auto-layout engine's
        # setComplexResult) when resizing the second/third/... instance,
        # seemingly because its internal object graph doesn't expect one
        # included-species declaration to be shared as a live child across
        # multiple distinct complex boxes during a relayout pass. Rather than
        # guess at a scheme CellDesigner's own object model will tolerate,
        # we only nest members into the FIRST instance drawn; every repeat
        # instance is left as a plain (unnested) opaque box — a state this
        # converter already produces routinely for complexes with no
        # UniProt-identified members, so it's known-safe.
        #
        # The "is this the first instance" decision itself now lives in
        # _complex_sizing() (shared with box-size enlargement, see its
        # docstring) — callers only invoke this function when that check
        # has already succeeded for `sid`, so no dedup check is needed here.
        instances = _complex_member_instances(sid)
        n = len(instances)
        if n == 0 or n > MAX_NESTED_MEMBERS:
            return
        PAD, GAP, MEMBER_W, MEMBER_H = 8, 6, 78, 30
        cols = max(1, min(4, round(n ** 0.5)))
        cached_incl_ids = _complex_incl_cache.setdefault(sid, [])
        for i, (ident, label, cls) in enumerate(instances):
            r, c = divmod(i, cols)
            mx = PAD + c * (MEMBER_W + GAP)
            my = PAD + 16 + r * (MEMBER_H + GAP)
            abs_x, abs_y = x + mx, y + my

            if i < len(cached_incl_ids):
                # FIX: a complex is often drawn more than once in a diagram
                # (the same complex can participate in several reactions).
                # <celldesigner:species> entries under listOfIncludedSpecies
                # are a MODEL-level (type-level) declaration of what a
                # complex species IS composed of — not a per-box one. Minting
                # a fresh set of incl_N entries every time the same sid gets
                # drawn again made the model claim the complex has
                # (real_member_count x instance_count) members in total,
                # while any single box only ever showed real_member_count of
                # them. That mismatch between the declared member-type count
                # and what any one instance actually renders is exactly the
                # kind of inconsistency that crashes CellDesigner's own
                # orthogonal auto-layout engine deep inside
                # ComplexBrief.getSymbolBounds (ArrayIndexOutOfBoundsException)
                # when it tries to reconcile the two. Reuse the existing
                # declaration for repeat instances instead of re-declaring it.
                incl_id = cached_incl_ids[i]
            else:
                incl_id = f'incl_{included_species_counter[0]}'
                included_species_counter[0] += 1
                incl_sp = etree.SubElement(incl_list, cd('species'), id=incl_id, name=label)
                etree.SubElement(incl_sp, cd('notes'))
                incl_ann = etree.SubElement(incl_sp, cd('annotation'))
                etree.SubElement(incl_ann, cd('complexSpecies')).text = sid
                id_el = etree.SubElement(incl_ann, cd('speciesIdentity'))
                etree.SubElement(id_el, cd('class')).text = cls
                if cls == 'PROTEIN':
                    if ident not in member_protein_ref_ids:
                        pid = f'mpr_{len(member_protein_ref_ids)}'
                        member_protein_ref_ids[ident] = pid
                        etree.SubElement(prot_list, cd('protein'), id=pid, name=label, type='GENERIC')
                    pid = member_protein_ref_ids[ident]
                    etree.SubElement(id_el, cd('proteinReference')).text = pid
                # SIMPLE_MOLECULE members have no reference-list entry in
                # CellDesigner's schema — the <class> element alone is enough.
                cached_incl_ids.append(incl_id)

            alias_id = f'{csa_alias_id}_m{i}'
            a = etree.SubElement(sa_list, cd('speciesAlias'), id=alias_id,
                                 species=incl_id, complexSpeciesAlias=csa_alias_id)
            etree.SubElement(a, cd('activity')).text = 'inactive'
            etree.SubElement(a, cd('bounds'), x=str(round(abs_x, 1)), y=str(round(abs_y, 1)),
                             w=str(MEMBER_W), h=str(MEMBER_H))
            etree.SubElement(a, cd('font'), size='9')
            etree.SubElement(a, cd('view'), state='usual')
            usual = etree.SubElement(a, cd('usualView'))
            etree.SubElement(usual, cd('innerPosition'), x=str(round(mx, 1)), y=str(round(my, 1)))
            etree.SubElement(usual, cd('boxSize'), width=str(MEMBER_W), height=str(MEMBER_H))
            etree.SubElement(usual, cd('singleLine'), width='1.0')
            etree.SubElement(usual, cd('paint'),
                             color=CD_CLASS_COLOUR.get(cls, 'ffccffcc'), scheme='Color')
            brief = etree.SubElement(a, cd('briefView'))
            etree.SubElement(brief, cd('innerPosition'), x='0', y='0')
            etree.SubElement(brief, cd('boxSize'), width='70', height='25')
            etree.SubElement(brief, cd('singleLine'), width='0.0')
            etree.SubElement(brief, cd('paint'), color='3fff0000', scheme='Color')
            etree.SubElement(a, cd('info'), state='empty', angle='0.0')


    # ── 2. Collect protein/gene/rna entries ──────────────────────────────────
    protein_entries = {}
    gene_entries    = {}
    rna_entries     = {}
    for sp in species_list:
        sid = sp.get('id')
        if sid not in ref_ids:
            continue
        cls  = species_classes[sid]
        name = sp.get('name', sid)
        if cls == 'PROTEIN': protein_entries[ref_ids[sid]] = name
        elif cls == 'GENE':  gene_entries[ref_ids[sid]]   = name
        elif cls == 'RNA':   rna_entries[ref_ids[sid]]    = name

    # ── 3. Extract pre-existing CellDesigner layout from source SBML ────────────
    #
    # Reactome (and other tools) embed CellDesigner layout directly inside the
    # SBML model annotation.  libsbml strips this when we write out L2V4, so by
    # the time we reach here the output file has no layout.  If the caller
    # provided the original source path we read the layout from *it* and use
    # those curated positions instead of the grid algorithm.

    def _extract_source_layout(src_path: Path):
        """Return (sid→(x,y,w,h), comp_id→(x,y,w,h), canvas_w, canvas_h) from
        the CellDesigner annotations already in src_path, or None if not present
        / invalid."""
        try:
            src_tree = etree.parse(str(src_path))
            src_root = src_tree.getroot()
        except Exception:
            return None

        # Model-level CD extension
        src_model = src_root.find(f'.//{{{NS_SBML}}}model')
        if src_model is None:
            return None
        src_ann = (src_model.find(f'{{{NS_SBML}}}annotation')
                   or src_model.find('annotation'))
        if src_ann is None:
            return None
        src_ext = src_ann.find(f'{{{NS_CD}}}extension')
        if src_ext is None:
            return None

        # Canvas size
        md = src_ext.find(f'{{{NS_CD}}}modelDisplay')
        canvas_w = float(md.get('sizeX', 0)) if md is not None else 0
        canvas_h = float(md.get('sizeY', 0)) if md is not None else 0

        # species bounds: speciesAlias + complexSpeciesAlias
        # Key: species attribute → (x, y, w, h)
        # We key by species ID so we can match against our processed species.
        sid_bounds = {}
        for tag in (f'{{{NS_CD}}}listOfSpeciesAliases',
                    f'{{{NS_CD}}}listOfComplexSpeciesAliases'):
            lst = src_ext.find(tag)
            if lst is None:
                continue
            for alias in lst:
                sid = alias.get('species', '')
                b   = alias.find(f'{{{NS_CD}}}bounds')
                if b is None:
                    # bounds sometimes sit directly as attributes on the alias
                    try:
                        x = float(alias.get('x', 0))
                        y = float(alias.get('y', 0))
                        w = float(alias.get('w', 0))
                        h = float(alias.get('h', 0))
                    except (TypeError, ValueError):
                        continue
                else:
                    try:
                        x = float(b.get('x', 0))
                        y = float(b.get('y', 0))
                        w = float(b.get('w', 0))
                        h = float(b.get('h', 0))
                    except (TypeError, ValueError):
                        continue
                if w > 0 and sid:
                    sid_bounds[sid] = (x, y, w, h)

        # compartment bounds
        comp_bounds_src = {}
        lst = src_ext.find(f'{{{NS_CD}}}listOfCompartmentAliases')
        if lst is not None:
            for ca in lst:
                cid = ca.get('compartment', '')
                b   = ca.find(f'{{{NS_CD}}}bounds')
                if b is not None and cid:
                    try:
                        x = float(b.get('x', 0))
                        y = float(b.get('y', 0))
                        w = float(b.get('w', 0))
                        h = float(b.get('h', 0))
                        if w > 0 and h > 0:
                            comp_bounds_src[cid] = (x, y, w, h)
                    except (TypeError, ValueError):
                        pass

        if not sid_bounds:
            return None
        return sid_bounds, comp_bounds_src, canvas_w, canvas_h

    # ═══════════════════════════════════════════════════════════════════════
    # PRIORITY PATH: build directly from the standard SBML Layout package
    # ═══════════════════════════════════════════════════════════════════════
    # This supersedes both the celldesigner-embedded-source path below and
    # the from-scratch grid layout further down. It's the only path that
    # reflects Reactome's actual curated layout, including native hub
    # duplication (multiple speciesGlyphs per species) and real per-reaction
    # hub points for editPoints — rather than reconstructing them heuristically.
    if layout_pkg is not None:
        lp_species_ids = {sid for _, sid, *_ in layout_pkg['species_glyphs']}
        our_species_ids = {sp.get('id') for sp in species_list}
        lp_coverage = (len(our_species_ids & lp_species_ids) /
                       max(len(our_species_ids), 1))
    else:
        lp_coverage = 0.0

    if layout_pkg is not None and lp_coverage >= 0.5:
        print(f"    Using SBML Layout package "
              f"({len(our_species_ids & lp_species_ids)}/{len(our_species_ids)} "
              f"species matched, coverage={lp_coverage:.0%})")

        def _fallback_size(name, cls):
            n = len(name)
            if cls == 'COMPLEX':
                return min(180, max(110, n * 5 + 40)), (56 if n > 40 else 40)
            if cls == 'SIMPLE_MOLECULE':
                return min(130, max(40, n * 7 + 10)), 30
            return min(170, max(50, n * 7 + 10)), 28

        canvas_w = layout_pkg['canvas_w'] or 1600
        canvas_h = layout_pkg['canvas_h'] or 1200

        model_ann = _ensure_annot(model)
        _remove_cd_ext(model_ann)
        _strip_model_dc_creator(model_ann)
        ext = etree.SubElement(model_ann, cd('extension'))
        etree.SubElement(ext, cd('modelVersion')).text = '4.0'
        etree.SubElement(ext, cd('modelDisplay'),
                         sizeX=str(int(canvas_w)), sizeY=str(int(canvas_h)))
        incl_list = etree.SubElement(ext, cd('listOfIncludedSpecies'))

        # ── Compartment aliases — one per compartmentGlyph, including the ──
        # degenerate 1x1 membrane placeholders Reactome already encodes.
        # Also set 'outside' on the compartment elements themselves so the
        # nesting (e.g. ER lumen / nucleoplasm inside cytosol) is explicit,
        # matching what Minerva writes.
        compartments_here = model.findall(f'.//{{{NS_SBML}}}compartment')
        comp_by_id_here = {c.get('id'): c for c in compartments_here}
        sp_per_comp_here = defaultdict(list)
        for sp in species_list:
            sp_per_comp_here[sp.get('compartment', 'default')].append(sp.get('id'))
        primary_cid_here = max(
            (c.get('id') for c in compartments_here),
            key=lambda c: len(sp_per_comp_here.get(c, [])),
            default=None)

        ca_list = etree.SubElement(ext, cd('listOfCompartmentAliases'))
        comp_alias_of = {}   # our compartment id → compartmentAlias id
        need_default = False
        for i, (glyph_id, (cid, bx, by, bw, bh)) in enumerate(
                layout_pkg['comp_glyphs'].items()):
            if cid not in comp_by_id_here:
                continue
            hidden = bw <= 1 and bh <= 1
            calid = f'ca_{i}'
            comp_alias_of[cid] = calid
            # FIX: Reactome's curated Layout package gives EVERY hidden/
            # membrane compartment (plasma membrane, ER membrane,
            # extracellular region, etc.) the identical degenerate 1x1
            # placeholder coordinate. Emitting a separate compartmentAlias
            # per hidden compartment therefore produces several distinct
            # shapes with perfectly overlapping, zero-area bounds.
            # CellDesigner's orthogonal auto-layout (jp.sbi.sbml.autoLayout)
            # can't disambiguate these ties when resolving shape containment
            # and throws ArrayIndexOutOfBoundsException(-1) partway through
            # doLayout(). Matching the (working) behaviour used elsewhere in
            # this file, we skip emitting the XML element for hidden
            # compartments entirely — comp_alias_of[cid] is redirected to
            # the primary compartment's alias further down, exactly like
            # Minerva does, so species/complexes still resolve correctly.
            if not hidden:
                ca = etree.SubElement(ca_list, cd('compartmentAlias'),
                                      id=calid, compartment=cid)
                etree.SubElement(ca, cd('class')).text = 'SQUARE'
                etree.SubElement(ca, cd('bounds'),
                                 x=str(round(bx, 1)), y=str(round(by, 1)),
                                 w=str(round(bw, 1)), h=str(round(bh, 1)))
                etree.SubElement(ca, cd('namePoint'),
                                 x=str(round(bx + 50, 1)),
                                 y=str(round(by + bh - 15, 1)))
                etree.SubElement(ca, cd('doubleLine'),
                                 thickness='12.0', outerWidth='2.0', innerWidth='1.0')
                etree.SubElement(ca, cd('paint'), color='FFCCCC00', scheme='Color')

            c_el = comp_by_id_here.get(cid)
            if c_el is not None and not c_el.get('outside') and cid != primary_cid_here:
                if hidden:
                    c_el.set('outside', 'default')
                    need_default = True
                elif primary_cid_here:
                    c_el.set('outside', primary_cid_here)

        for cid in comp_by_id_here:
            if cid not in comp_alias_of:
                comp_alias_of[cid] = comp_alias_of.get(primary_cid_here, '')

        # FIX: species/complexes logically assigned to a HIDDEN (1x1,
        # membrane-only) compartment were getting compartmentAlias pointing
        # at that tiny, far-off placeholder — even though they're drawn (via
        # their own real x/y bounds) sitting inside the big, visible primary
        # compartment. That mismatch between "where it's drawn" and "which
        # compartment shape it's registered as a child of" is what broke
        # click-selection: CellDesigner never associated the shape with the
        # compartment box it's actually rendered on top of. Verified against
        # Minerva's output directly — it NEVER points a species/complex
        # alias at a hidden compartment (0 out of 148 in this pathway); it
        # always redirects those to the real visible compartment instead.
        primary_calid = comp_alias_of.get(primary_cid_here, '')
        for i, (glyph_id, (cid, bx, by, bw, bh)) in enumerate(
                layout_pkg['comp_glyphs'].items()):
            if bw <= 1 and bh <= 1 and cid in comp_alias_of and primary_calid:
                comp_alias_of[cid] = primary_calid

        # FIX: the PRIMARY compartment (cytosol here — the one hosting
        # nearly every top-level complex in the diagram) was the one
        # compartment left with no 'outside' attribute at all, because the
        # loop above explicitly skips it (`cid != primary_cid_here`).
        # Minerva sets outside="default" on it too. Leaving it unset means
        # this compartment has no defined containment relationship in the
        # model at all — unlike every other compartment — which is why
        # clicking a complex sitting on top of *this* compartment (but not
        # complexes nested inside another complex, or apparently anything
        # else) fell through to the compartment instead of selecting it.
        primary_el = comp_by_id_here.get(primary_cid_here)
        if primary_el is not None and not primary_el.get('outside'):
            primary_el.set('outside', 'default')
            need_default = True

        # Minerva always declares a 'default' compartment regardless of
        # whether any hidden/membrane compartment needed it — do the same,
        # since the primary compartment now points at it unconditionally.
        need_default = True
        if need_default and 'default' not in comp_by_id_here:
            default_el = etree.SubElement(model, etree.QName(NS_SBML, 'compartment'))
            default_el.set('metaid', 'default')
            default_el.set('id', 'default')
            default_el.set('name', 'default')
            default_el.set('size', '1')
            default_el.set('units', 'volume')
            list_of_comp = model.find(f'.//{{{NS_SBML}}}listOfCompartments')
            if list_of_comp is not None:
                model.remove(default_el)
                list_of_comp.append(default_el)

        # ── protein/gene/RNA reference lists ───────────────────────────────
        prot_list = etree.SubElement(ext, cd('listOfProteins'))
        gene_list = etree.SubElement(ext, cd('listOfGenes'))
        rna_list  = etree.SubElement(ext, cd('listOfRNAs'))
        etree.SubElement(ext, cd('listOfAntisenseRNAs'))
        for sid, (ref_type, rid) in species_to_ref.items():
            name = next((sp.get('name', sid) for sp in species_list
                         if sp.get('id') == sid), sid)
            cls = species_classes[sid]
            if cls == 'PROTEIN':
                etree.SubElement(prot_list, cd('protein'), id=rid, name=name, type='GENERIC')
            elif cls == 'GENE':
                etree.SubElement(gene_list, cd('gene'), id=rid, name=name, type='GENE')
            elif cls == 'RNA':
                etree.SubElement(rna_list, cd('RNA'), id=rid, name=name, type='RNA')
        etree.SubElement(ext, cd('listOfLayers'))

        # ── species aliases — ONE PER GLYPH, so hub species keep exactly ───
        # the same duplication Reactome's own layout already has.
        csa_list = etree.SubElement(ext, cd('listOfComplexSpeciesAliases'))
        sa_list  = etree.SubElement(ext, cd('listOfSpeciesAliases'))
        glyph_to_alias = {}   # layout glyph id → CellDesigner alias id
        sid_to_aliases = defaultdict(list)   # species id → [(alias_id, cx, cy), ...]
        sid_to_first_alias = {}

        alias_idx = 0
        for glyph_id, sid, x, y, w, h in layout_pkg['species_glyphs']:
            sp_elem = next((s for s in species_list if s.get('id') == sid), None)
            if sp_elem is None:
                continue
            name = sp_elem.get('name', sid)
            cls = species_classes.get(sid, 'SIMPLE_MOLECULE')
            if w <= 0 or h <= 0:
                w, h = _fallback_size(name, cls)
            should_nest = False
            if cls == 'COMPLEX':
                min_w, min_h, should_nest = _complex_sizing(sid)
                w, h = max(w, min_w), max(h, min_h)
            comp_id = sp_elem.get('compartment', '')
            calid = comp_alias_of.get(comp_id, '')

            tag_name = 'complexSpeciesAlias' if cls == 'COMPLEX' else 'speciesAlias'
            parent = csa_list if cls == 'COMPLEX' else sa_list
            alias_id = f'sa_{alias_idx}'
            alias_idx += 1
            glyph_to_alias[glyph_id] = alias_id
            sid_to_aliases[sid].append((alias_id, x + w / 2, y + h / 2))
            if sid not in sid_to_first_alias:
                sid_to_first_alias[sid] = alias_id

            a = etree.SubElement(parent, cd(tag_name), id=alias_id, species=sid)
            if calid:
                a.set('compartmentAlias', calid)
            etree.SubElement(a, cd('activity')).text = 'inactive'
            etree.SubElement(a, cd('bounds'),
                             x=str(round(x, 1)), y=str(round(y, 1)),
                             w=str(round(w, 1)), h=str(round(h, 1)))
            etree.SubElement(a, cd('font'), size='12')
            etree.SubElement(a, cd('view'), state='usual')
            if cls == 'COMPLEX':
                # CellDesigner requires these on every complexSpeciesAlias —
                # they store the box's collapsed-view state. Omitting them
                # doesn't break XML validity or visual rendering, but it
                # does leave the complex's interactive object incompletely
                # constructed, which is why complexes sitting on top of a
                # compartment box couldn't be clicked/selected: clicks fell
                # through to the compartment underneath instead.
                etree.SubElement(a, cd('backupSize'), w='0.0', h='0.0')
                etree.SubElement(a, cd('backupView'), state='none')
            usual = etree.SubElement(a, cd('usualView'))
            etree.SubElement(usual, cd('innerPosition'), x='0', y='0')
            etree.SubElement(usual, cd('boxSize'), width=str(round(w, 1)), height=str(round(h, 1)))
            etree.SubElement(usual, cd('singleLine'), width='1.0')
            etree.SubElement(usual, cd('paint'), color=CD_CLASS_COLOUR.get(cls, 'FFCCFFCC'), scheme='Color')
            brief = etree.SubElement(a, cd('briefView'))
            etree.SubElement(brief, cd('innerPosition'), x='0', y='0')
            etree.SubElement(brief, cd('boxSize'), width='70', height='25')
            etree.SubElement(brief, cd('singleLine'), width='1.0')
            etree.SubElement(brief, cd('paint'), color=CD_CLASS_COLOUR.get(cls, 'FFCCFFCC'), scheme='Color')
            etree.SubElement(a, cd('info'), state='empty', angle='0.0')

            if cls == 'COMPLEX' and should_nest:
                _emit_complex_members(alias_id, sid, x, y, w, h, sa_list, incl_list, prot_list)

        # species not covered by the layout package (rare) still need an alias
        for sp in species_list:
            sid = sp.get('id')
            if sid in sid_to_first_alias:
                continue
            name = sp.get('name', sid)
            cls = species_classes.get(sid, 'SIMPLE_MOLECULE')
            w, h = _fallback_size(name, cls)
            should_nest = False
            if cls == 'COMPLEX':
                min_w, min_h, should_nest = _complex_sizing(sid)
                w, h = max(w, min_w), max(h, min_h)
            x, y = canvas_w + 50, 50 + alias_idx * (h + 10)
            comp_id = sp.get('compartment', '')
            calid = comp_alias_of.get(comp_id, '')
            tag_name = 'complexSpeciesAlias' if cls == 'COMPLEX' else 'speciesAlias'
            parent = csa_list if cls == 'COMPLEX' else sa_list
            alias_id = f'sa_{alias_idx}'
            alias_idx += 1
            sid_to_aliases[sid].append((alias_id, x + w / 2, y + h / 2))
            sid_to_first_alias[sid] = alias_id
            a = etree.SubElement(parent, cd(tag_name), id=alias_id, species=sid)
            if calid:
                a.set('compartmentAlias', calid)
            etree.SubElement(a, cd('activity')).text = 'inactive'
            etree.SubElement(a, cd('bounds'), x=str(round(x, 1)), y=str(round(y, 1)),
                             w=str(round(w, 1)), h=str(round(h, 1)))
            etree.SubElement(a, cd('font'), size='12')
            etree.SubElement(a, cd('view'), state='usual')
            if cls == 'COMPLEX':
                etree.SubElement(a, cd('backupSize'), w='0.0', h='0.0')
                etree.SubElement(a, cd('backupView'), state='none')
            usual = etree.SubElement(a, cd('usualView'))
            etree.SubElement(usual, cd('innerPosition'), x='0', y='0')
            etree.SubElement(usual, cd('boxSize'), width=str(round(w, 1)), height=str(round(h, 1)))
            etree.SubElement(usual, cd('singleLine'), width='1.0')
            etree.SubElement(usual, cd('paint'), color=CD_CLASS_COLOUR.get(cls, 'FFCCFFCC'), scheme='Color')
            brief = etree.SubElement(a, cd('briefView'))
            etree.SubElement(brief, cd('innerPosition'), x='0', y='0')
            etree.SubElement(brief, cd('boxSize'), width='70', height='25')
            etree.SubElement(brief, cd('singleLine'), width='1.0')
            etree.SubElement(brief, cd('paint'), color=CD_CLASS_COLOUR.get(cls, 'FFCCFFCC'), scheme='Color')
            etree.SubElement(a, cd('info'), state='empty', angle='0.0')

            if cls == 'COMPLEX' and should_nest:
                _emit_complex_members(alias_id, sid, x, y, w, h, sa_list, incl_list, prot_list)

        # species identity annotations (once per species, not per alias)
        for sp in species_list:
            sid = sp.get('id')
            cls = species_classes.get(sid, 'SIMPLE_MOLECULE')
            sp_ann = _ensure_annot(sp)
            _remove_cd_ext(sp_ann)
            sp_ext = etree.Element(cd('extension'))
            sp_ann.insert(0, sp_ext)
            identity = etree.SubElement(sp_ext, cd('speciesIdentity'))
            etree.SubElement(identity, cd('class')).text = cls
            if _is_hypothetical_set(sp):
                etree.SubElement(identity, cd('hypothetical')).text = 'true'
            if sid in species_to_ref:
                ref_type, rid = species_to_ref[sid]
                etree.SubElement(identity, cd(ref_type)).text = rid
            etree.SubElement(identity, cd('name')).text = sp.get('name', sid)
            etree.SubElement(sp_ext, cd('positionToCompartment')).text = 'inside'

        def _pick_alias(sid, glyph_hint=None):
            """Prefer the exact glyph the reaction's speciesReferenceGlyph
            pointed at; fall back to the species' first known alias."""
            if glyph_hint and glyph_hint in glyph_to_alias:
                return glyph_to_alias[glyph_hint]
            return sid_to_first_alias.get(sid, '')

        def _alias_pos(alias_id, sid):
            for aid, cx, cy in sid_to_aliases.get(sid, []):
                if aid == alias_id:
                    return cx, cy
            return None

        def _editpoints_from_curve(curve_pts):
            """Convert a list of absolute (x,y) waypoints — as extracted
            straight from Reactome's own <layout:curve> — into CellDesigner's
            fractional editPoints format. Only the INTERIOR points (excluding
            the first/last, which are just the two endpoints) become bends;
            a plain 2-point curve has no interior points and returns None.

            This is the actual routing data Reactome computed to steer a link
            around other nodes — it was extracted earlier but never used
            past a single hub point on the main line, and never at all for
            secondary reactant/product links or modifiers, which drew as
            straight point-to-point lines regardless of what sat between
            them. That's what was causing lines to run straight through
            complex/protein boxes instead of routing around them like
            Minerva's output does.
            """
            if not curve_pts or len(curve_pts) <= 2:
                return None
            x0, y0 = curve_pts[0]
            x1, y1 = curve_pts[-1]
            dx = (x1 - x0) or 1.0
            dy = (y1 - y0) or 1.0
            parts = []
            for vx, vy in curve_pts[1:-1]:
                fx = (vx - x0) / dx
                fy = (vy - y0) / dy
                parts.append(f'{fx:.4f},{fy:.4f}')
            return ' '.join(parts) if parts else None

        NS_RDF_L = "http://www.w3.org/1999/02/22-rdf-syntax-ns#"

        def _ref_alias_annotation(ref_el, alias_id):
            ref_annot = _ensure_annot(ref_el)
            _remove_cd_ext(ref_annot)
            ref_ext = etree.Element(cd('extension'))
            ref_annot.insert(0, ref_ext)
            etree.SubElement(ref_ext, cd('alias')).text = alias_id

        # ── reactions ────────────────────────────────────────────────────
        for rxn in model.findall(f'.//{{{NS_SBML}}}reaction'):
            rid = rxn.get('id', '')
            r_refs = rxn.findall(f'.//{{{NS_SBML}}}listOfReactants/'
                                 f'{{{NS_SBML}}}speciesReference')
            p_refs = rxn.findall(f'.//{{{NS_SBML}}}listOfProducts/'
                                 f'{{{NS_SBML}}}speciesReference')
            m_refs = rxn.findall(f'.//{{{NS_SBML}}}listOfModifiers/'
                                 f'{{{NS_SBML}}}modifierSpeciesReference')
            for ref in r_refs:
                if not ref.get('sboTerm'):
                    ref.set('sboTerm', 'SBO:0000010')
            for ref in p_refs:
                if not ref.get('sboTerm'):
                    ref.set('sboTerm', 'SBO:0000011')
            for mod in m_refs:
                if not mod.get('sboTerm'):
                    mod.set('sboTerm', 'SBO:0000013')

            rg_data = layout_pkg['rxn_glyphs'].get(rid, {})
            # species id → glyph id this reaction's own layout points it to
            ref_glyph_for = {r['species']: r['glyph'] for r in rg_data.get('refs', [])
                             if r.get('species')}

            r_cls = [species_classes.get(r.get('species'), 'SIMPLE_MOLECULE') for r in r_refs]
            p_cls = [species_classes.get(r.get('species'), 'SIMPLE_MOLECULE') for r in p_refs]
            if 'GENE' in r_cls and 'RNA' in p_cls:
                rtype = 'TRANSCRIPTION'
            elif 'RNA' in r_cls and 'PROTEIN' in p_cls:
                rtype = 'TRANSLATION'
            elif r_refs and p_refs:
                rtype = 'STATE_TRANSITION'
            else:
                rtype = 'TRANSITION'

            rxn_ann = _ensure_annot(rxn)
            _remove_cd_ext(rxn_ann)
            rxn_ext = etree.Element(cd('extension'))
            rxn_ann.insert(0, rxn_ext)
            etree.SubElement(rxn_ext, cd('reactionType')).text = rtype

            # ── Pick the BASE reactant/product from the layout's own primary
            # designation (first SUBSTRATE / first PRODUCT in the reaction
            # glyph's listOfSpeciesReferenceGlyphs), not from core SBML's
            # listOfReactants[0]/listOfProducts[0]. Those two orderings can
            # (and do) disagree — confirmed directly on this file, e.g.
            # reaction_112042: core SBML lists species_60951 first, but the
            # layout's actual primary substrate (the one Reactome routed the
            # main bent line through) is species_167443. Picking the
            # core-SBML-first species as "base" routes the hub-derived bend
            # onto the wrong node while the real primary substrate falls back
            # to a plain straight reactantLink — across the whole diagram
            # that mismatch is what produces the long crossing lines.
            layout_refs = rg_data.get('refs', [])
            primary_sub_ref = next((r for r in layout_refs
                                    if r.get('role') == 'SUBSTRATE' and r.get('species')), None)
            primary_prod_ref = next((r for r in layout_refs
                                     if r.get('role') == 'PRODUCT' and r.get('species')), None)
            primary_sub = primary_sub_ref['species'] if primary_sub_ref else None
            primary_prod = primary_prod_ref['species'] if primary_prod_ref else None

            r_species_set = {r.get('species') for r in r_refs}
            p_species_set = {r.get('species') for r in p_refs}

            base_r_sid = (primary_sub if primary_sub in r_species_set
                          else (r_refs[0].get('species') if r_refs else None))
            base_p_sid = (primary_prod if primary_prod in p_species_set
                          else (p_refs[0].get('species') if p_refs else None))
            base_r_alias = (_pick_alias(base_r_sid, ref_glyph_for.get(base_r_sid))
                            if base_r_sid else '')
            base_p_alias = (_pick_alias(base_p_sid, ref_glyph_for.get(base_p_sid))
                            if base_p_sid else '')

            base_r_list = etree.SubElement(rxn_ext, cd('baseReactants'))
            if base_r_sid:
                br = etree.SubElement(base_r_list, cd('baseReactant'),
                                      species=base_r_sid, alias=base_r_alias)
                etree.SubElement(br, cd('linkAnchor'), position='E')

            base_p_list = etree.SubElement(rxn_ext, cd('baseProducts'))
            if base_p_sid:
                bp = etree.SubElement(base_p_list, cd('baseProduct'),
                                      species=base_p_sid, alias=base_p_alias)
                etree.SubElement(bp, cd('linkAnchor'), position='W')

            reactant_links = etree.SubElement(rxn_ext, cd('listOfReactantLinks'))
            for ref in r_refs:
                sid = ref.get('species')
                if sid == base_r_sid:
                    continue
                aid = _pick_alias(sid, ref_glyph_for.get(sid))
                rl = etree.SubElement(reactant_links, cd('reactantLink'),
                                      reactant=sid, alias=aid)
                rl_conn = etree.SubElement(rl, cd('connectScheme'), connectPolicy='direct')
                rl_ld = etree.SubElement(rl_conn, cd('listOfLineDirection'))
                etree.SubElement(rl_ld, cd('lineDirection'), index='0', value='unknown')
                etree.SubElement(rl, cd('line'), width='1.0', color='ff000000', type='Straight')

            product_links = etree.SubElement(rxn_ext, cd('listOfProductLinks'))
            for ref in p_refs:
                sid = ref.get('species')
                if sid == base_p_sid:
                    continue
                aid = _pick_alias(sid, ref_glyph_for.get(sid))
                pl = etree.SubElement(product_links, cd('productLink'),
                                      product=sid, alias=aid)
                pl_conn = etree.SubElement(pl, cd('connectScheme'), connectPolicy='direct')
                pl_ld = etree.SubElement(pl_conn, cd('listOfLineDirection'))
                etree.SubElement(pl_ld, cd('lineDirection'), index='0', value='unknown')
                etree.SubElement(pl, cd('line'), width='1.0', color='ff000000', type='Straight')

            # ── editPoints from Reactome's OWN curated hub point ───────────
            # rg_data['hub_bbox'] is the reactionGlyph's own boundingBox —
            # the little junction marker CellDesigner/Reactome draws where
            # substrate, product, and catalyst lines all meet. Converting
            # its centre into a fraction of the reactant→product ALIAS
            # bounding box gives the bend Reactome intended.
            #
            # NOTE: an earlier version of this fix tried to stitch the base
            # reactant's own curve + this backbone + the base product's own
            # curve into one continuous path, and normalize its interior
            # points against the OVERALL span of that stitched path. That's
            # unsafe: whenever the stitched path is nearly vertical or
            # nearly horizontal, the perpendicular axis's span is close to
            # zero, and dividing by it blows small legitimate offsets up
            # into huge fractions — sending bend points far off-canvas as
            # long diagonal lines shooting across the whole diagram (exactly
            # what showed up after that change). Normalizing against the
            # ALIAS bounding box (as below) uses a span that's tied to actual
            # node separation, not to a specific curve's incidental
            # orientation, so it doesn't have this failure mode.
            #
            # CellDesigner requires listOfLineDirection to have exactly
            # (number of editPoints + 1) entries — one per line segment.
            # Get this wrong and CellDesigner throws
            # ArrayIndexOutOfBoundsException while rendering the reaction,
            # because it indexes into the direction list once per segment
            # implied by editPoints. This MUST be computed before writing
            # <connectScheme>, not after.
            # Anchor/bend points disabled: reaction lines are always drawn
            # straight (no editPoints element written), so no anchor markers
            # appear on the connecting lines.
            edit_points_str = None

            n_segments = (len(edit_points_str.split()) if edit_points_str else 0) + 1

            conn = etree.SubElement(rxn_ext, cd('connectScheme'),
                                    connectPolicy='direct', rectangleIndex='0')
            ld = etree.SubElement(conn, cd('listOfLineDirection'))
            for seg_i in range(n_segments):
                etree.SubElement(ld, cd('lineDirection'), index=str(seg_i), value='unknown')

            if edit_points_str:
                etree.SubElement(rxn_ext, cd('editPoints')).text = edit_points_str

            mod_list = etree.SubElement(rxn_ext, cd('listOfModification'))
            for mod in m_refs:
                sid = mod.get('species')
                aid = _pick_alias(sid, ref_glyph_for.get(sid))
                mod_elem = etree.SubElement(mod_list, cd('modification'),
                                            type='CATALYSIS', modifiers=sid, aliases=aid,
                                            targetLineIndex='-1,3')
                mc = etree.SubElement(mod_elem, cd('connectScheme'), connectPolicy='direct')
                ml = etree.SubElement(mc, cd('listOfLineDirection'))
                etree.SubElement(ml, cd('lineDirection'), index='0', value='unknown')
                etree.SubElement(mod_elem, cd('line'), width='1.0', color='ff000000')

            etree.SubElement(rxn_ext, cd('line'), width='1.0', color='ff000000', type='Straight')

            for ref in r_refs:
                sid = ref.get('species')
                _ref_alias_annotation(ref, base_r_alias if sid == base_r_sid
                                      else _pick_alias(sid, ref_glyph_for.get(sid)))
            for ref in p_refs:
                sid = ref.get('species')
                _ref_alias_annotation(ref, base_p_alias if sid == base_p_sid
                                      else _pick_alias(sid, ref_glyph_for.get(sid)))
            for mod in m_refs:
                sid = mod.get('species')
                _ref_alias_annotation(mod, _pick_alias(sid, ref_glyph_for.get(sid)))

        # ── metaids (CellDesigner AutoLayout requires them everywhere) ─────
        _mid = [0]
        def _ensure_metaid(elem, prefix):
            if not elem.get('metaid'):
                _mid[0] += 1
                elem.set('metaid', f'{prefix}_{_mid[0]}')
        for e in model.findall(f'.//{{{NS_SBML}}}compartment'):
            _ensure_metaid(e, 'c')
        for e in model.findall(f'.//{{{NS_SBML}}}species'):
            _ensure_metaid(e, 's')
        for rxn in model.findall(f'.//{{{NS_SBML}}}reaction'):
            _ensure_metaid(rxn, 'r')
            for ref in rxn.findall(f'.//{{{NS_SBML}}}speciesReference'):
                _ensure_metaid(ref, 'sr')
            for ref in rxn.findall(f'.//{{{NS_SBML}}}modifierSpeciesReference'):
                _ensure_metaid(ref, 'mr')

        etree.SubElement(ext, cd('listOfGroups'))
        etree.SubElement(ext, cd('listOfBlockDiagrams'))

        nsmap = {None: NS_SBML, 'celldesigner': NS_CD}
        new_root = etree.Element(etree.QName(NS_SBML, 'sbml'), nsmap=nsmap)
        for attr, val in root.attrib.items():
            new_root.set(attr, val)
        for child in list(root):
            new_root.append(child)
        etree.ElementTree(new_root).write(
            str(xml_path), xml_declaration=True, encoding='UTF-8', pretty_print=True)
        print(f"    CellDesigner annotations built from SBML Layout package "
              f"({len(species_list)} species → {alias_idx} aliases, "
              f"{len(model.findall(f'.//{{{NS_SBML}}}reaction'))} reactions, "
              f"{len(compartments_here)} compartments)")
        return

    # Try to use source layout if available
    source_layout = _extract_source_layout(source_path) if source_path else None

    if source_layout is not None:
        src_sid_bounds, src_comp_bounds, src_canvas_w, src_canvas_h = source_layout

        # Match source species IDs → our (processed) species IDs.
        # Reactome: source sid == "s_id_<layout_id>", our sid == same or similar.
        # First try exact match; then try stripping common prefixes.
        def _match_sid(our_sid):
            if our_sid in src_sid_bounds:
                return our_sid
            # Reactome pattern: source has "s_id_<X>", our id may be "<X>" or "s_id_<X>"
            for prefix in ('s_id_', 'sp_', 's_'):
                candidate = prefix + our_sid
                if candidate in src_sid_bounds:
                    return candidate
            # Try stripping prefixes from our_sid
            for prefix in ('s_id_', 'sp_', 's_'):
                if our_sid.startswith(prefix):
                    stripped = our_sid[len(prefix):]
                    if stripped in src_sid_bounds:
                        return stripped
            return None

        matched = {sp.get('id'): _match_sid(sp.get('id',''))
                   for sp in species_list}
        matched = {k: v for k, v in matched.items() if v is not None}
        coverage = len(matched) / max(len(species_list), 1)

        if coverage >= 0.5:
            # Enough species matched — use the source layout.
            print(f"    Using pre-existing CellDesigner layout from source "
                  f"({len(matched)}/{len(species_list)} species matched, "
                  f"coverage={coverage:.0%})")

            # ── canvas ────────────────────────────────────────────────────────
            canvas_w = src_canvas_w if src_canvas_w > 0 else 1600
            canvas_h = src_canvas_h if src_canvas_h > 0 else 1200

            # ── model-level CD extension ──────────────────────────────────────
            model_ann = _ensure_annot(model)
            _remove_cd_ext(model_ann)
            _strip_model_dc_creator(model_ann)
            ext = etree.SubElement(model_ann, cd('extension'))
            etree.SubElement(ext, cd('modelVersion')).text = '4.0'
            etree.SubElement(ext, cd('modelDisplay'),
                             sizeX=str(int(canvas_w)), sizeY=str(int(canvas_h)))
            incl_list = etree.SubElement(ext, cd('listOfIncludedSpecies'))

            # ── compartment aliases ───────────────────────────────────────────
            # Map source compartment IDs to our compartment IDs by name.
            our_comp_name = {c.get('id',''): c.get('name','').lower()
                             for c in model.findall(f'.//{{{NS_SBML}}}compartment')}
            src_comp_name = {}  # src_comp_id → name
            if source_path:
                try:
                    _st = etree.parse(str(source_path))
                    _sr = _st.getroot()
                    for _c in _sr.findall(f'.//{{{NS_SBML}}}compartment'):
                        src_comp_name[_c.get('id','')] = _c.get('name','').lower()
                except Exception:
                    pass

            # Build name→src_comp_id reverse map
            name_to_src_comp = {v: k for k, v in src_comp_name.items()}

            # FIX: figure out which compartment is "primary" (most species,
            # preferring one named cytosol) BEFORE deciding alias ids, so
            # hidden compartments can be redirected to it below instead of
            # each getting their own overlapping placeholder shape.
            _sp_count_per_comp = defaultdict(int)
            for sp in species_list:
                _sp_count_per_comp[sp.get('compartment', '')] += 1
            _cytosol_cid = next(
                (c for c, n in our_comp_name.items() if 'cytosol' in n), None)
            primary_cid_fallback = _cytosol_cid or max(
                our_comp_name, key=lambda c: _sp_count_per_comp.get(c, 0),
                default=None)

            ca_list = etree.SubElement(ext, cd('listOfCompartmentAliases'))
            comp_idx = 0
            placed_comps = set()
            our_cid_to_alias_id = {}   # comp_id → compartmentAlias id we just created
            primary_alias_id = None
            for our_cid, our_name in our_comp_name.items():
                src_cid = name_to_src_comp.get(our_name)
                bounds  = src_comp_bounds.get(src_cid) if src_cid else None
                if bounds and bounds[2] > 1:
                    bx, by, bw, bh = bounds
                    hidden = False
                else:
                    # Hidden compartment
                    bx, by, bw, bh = canvas_w / 2, canvas_h + 10, 1.0, 1.0
                    hidden = True

                # FIX: every hidden compartment shares this exact (bx, by,
                # bw, bh) placeholder, so emitting a compartmentAlias per
                # hidden compartment creates several shapes with identical,
                # perfectly-overlapping, zero-area bounds. CellDesigner's
                # orthogonal auto-layout (jp.sbi.sbml.autoLayout) can't
                # disambiguate the tie when resolving shape containment and
                # throws ArrayIndexOutOfBoundsException(-1) partway through
                # doLayout(). Skip the element for hidden compartments —
                # they resolve to the primary compartment's alias instead,
                # same as the SBML-Layout-package branch above.
                if hidden:
                    continue

                alias_id = f'ca_{comp_idx}'
                comp_idx += 1
                placed_comps.add(our_cid)
                our_cid_to_alias_id[our_cid] = alias_id
                if our_cid == primary_cid_fallback:
                    primary_alias_id = alias_id
                ca = etree.SubElement(ca_list, cd('compartmentAlias'),
                                      id=alias_id, compartment=our_cid)
                etree.SubElement(ca, cd('class')).text = 'SQUARE'
                etree.SubElement(ca, cd('bounds'),
                                 x=str(round(bx, 1)), y=str(round(by, 1)),
                                 w=str(round(bw, 1)), h=str(round(bh, 1)))
                np_x = round(bx + 50, 1)
                np_y = round(by + bh - 15, 1)
                etree.SubElement(ca, cd('namePoint'), x=str(np_x), y=str(np_y))
                etree.SubElement(ca, cd('doubleLine'),
                                 thickness='12.0', outerWidth='2.0', innerWidth='1.0')
                etree.SubElement(ca, cd('paint'), color='FFCCCC00', scheme='Color')

            # Any compartment we skipped (hidden) — or that somehow never
            # got an alias — resolves to the primary compartment's alias,
            # falling back to whatever alias id was created first.
            if primary_alias_id is None:
                primary_alias_id = next(iter(our_cid_to_alias_id.values()), 'ca_0')
            for our_cid in our_comp_name:
                if our_cid not in our_cid_to_alias_id:
                    our_cid_to_alias_id[our_cid] = primary_alias_id

            # ── protein/gene/RNA reference lists ──────────────────────────────
            prot_list = etree.SubElement(ext, cd('listOfProteins'))
            gene_list = etree.SubElement(ext, cd('listOfGenes'))
            rna_list  = etree.SubElement(ext, cd('listOfRNAs'))
            etree.SubElement(ext, cd('listOfAntisenseRNAs'))
            for sid, (ref_type, rid) in species_to_ref.items():
                name = next((sp.get('name', sid) for sp in species_list
                             if sp.get('id') == sid), sid)
                cls = species_classes[sid]
                if cls == 'PROTEIN':
                    etree.SubElement(prot_list, cd('protein'),
                                     id=rid, name=name, type='GENERIC')
                elif cls == 'GENE':
                    etree.SubElement(gene_list, cd('gene'),
                                     id=rid, name=name, type='GENE')
                elif cls == 'RNA':
                    etree.SubElement(rna_list, cd('RNA'),
                                     id=rid, name=name, type='RNA')
            etree.SubElement(ext, cd('listOfLayers'))

            # ── per-compartment alias lists (complex first, then simple) ──────
            csa_list = etree.SubElement(ext, cd('listOfComplexSpeciesAliases'))
            sa_list  = etree.SubElement(ext, cd('listOfSpeciesAliases'))

            alias_idx   = 0
            sid_to_alias = {}          # sid → id of the FIRST/default alias
            sid_to_aliases = defaultdict(list)   # sid → [(alias_id, cx, cy), ...]

            # Determine which compartment alias to use for each species
            sp_to_comp = {sp.get('id'): sp.get('compartment','')
                          for sp in species_list}
            # our_cid_to_alias_id was already built above, alongside alias
            # creation, so hidden compartments correctly point at the
            # primary compartment's alias instead of a nonexistent id.

            # ── FIX: identify hub species that need multiple visual copies ────
            # Reactome/CellDesigner conventionally re-draws small, heavily-shared
            # participants (ATP, ADP, H2O, Pi, Ca2+, cAMP, ...) once per cluster
            # of reactions that use them, rather than routing every reaction back
            # to one global instance. Without this, a handful of cofactors turn
            # into hairball hubs with edges radiating across the whole canvas —
            # exactly what happened previously. We rebuild that behaviour here.
            all_reactions_elems = model.findall(f'.//{{{NS_SBML}}}reaction')

            def _rxn_participants(rxn_el):
                r = [s.get('species') for s in rxn_el.findall(
                    f'.//{{{NS_SBML}}}listOfReactants/{{{NS_SBML}}}speciesReference')]
                p = [s.get('species') for s in rxn_el.findall(
                    f'.//{{{NS_SBML}}}listOfProducts/{{{NS_SBML}}}speciesReference')]
                m = [s.get('species') for s in rxn_el.findall(
                    f'.//{{{NS_SBML}}}listOfModifiers/{{{NS_SBML}}}modifierSpeciesReference')]
                return [x for x in r if x], [x for x in p if x], [x for x in m if x]

            species_degree = defaultdict(int)
            rxn_participant_cache = {}
            for rxn_el in all_reactions_elems:
                r, p, m = _rxn_participants(rxn_el)
                rxn_participant_cache[rxn_el] = (r, p, m)
                for sid in set(r) | set(p) | set(m):
                    species_degree[sid] += 1

            HUB_MIN_DEGREE   = 4      # reactions a species must touch to qualify
            HUB_CLUSTER_DIST = 450.0  # px — reaction partner-centroids closer than
                                       # this merge into the same duplicate alias
            HUB_MAX_ALIASES  = 6      # cap duplicates per species

            def _known_pos(sid):
                key = matched.get(sid)
                if key and key in src_sid_bounds:
                    x, y, w, h = src_sid_bounds[key]
                    return x + w / 2, y + h / 2
                return None

            hub_sids = {sid for sid, deg in species_degree.items()
                        if deg >= HUB_MIN_DEGREE}

            # For each hub species, collect the centroid of its OTHER reaction
            # partners for every reaction it takes part in, then greedily
            # cluster those centroids so nearby reactions share one duplicate.
            hub_cluster_targets = {}   # sid → [(cx, cy), ...] cluster centres
            for sid in hub_sids:
                centroids = []
                for rxn_el, (r, p, m) in rxn_participant_cache.items():
                    if sid not in r and sid not in p and sid not in m:
                        continue
                    others = [s for s in (r + p + m) if s and s != sid]
                    pts = [pt for pt in (_known_pos(o) for o in others) if pt]
                    if pts:
                        cx = sum(pt[0] for pt in pts) / len(pts)
                        cy = sum(pt[1] for pt in pts) / len(pts)
                        centroids.append((cx, cy))
                clusters = []   # [[cx_sum, cy_sum, n], ...]
                for cx, cy in centroids:
                    best = None
                    for cl in clusters:
                        ccx, ccy = cl[0] / cl[2], cl[1] / cl[2]
                        if ((ccx - cx) ** 2 + (ccy - cy) ** 2) ** 0.5 < HUB_CLUSTER_DIST:
                            best = cl
                            break
                    if best is not None:
                        best[0] += cx; best[1] += cy; best[2] += 1
                    else:
                        clusters.append([cx, cy, 1])
                clusters.sort(key=lambda cl: -cl[2])
                clusters = clusters[:HUB_MAX_ALIASES]
                hub_cluster_targets[sid] = [(cl[0] / cl[2], cl[1] / cl[2])
                                            for cl in clusters]

            for sp in species_list:
                sid  = sp.get('id', '')
                name = sp.get('name', sid)
                cls  = species_classes.get(sid, 'SIMPLE_MOLECULE')
                cid  = sp_to_comp.get(sid, '')
                comp_alias_ref = our_cid_to_alias_id.get(cid, '')

                src_key = matched.get(sid)
                if src_key and src_key in src_sid_bounds:
                    ax, ay, aw, ah = src_sid_bounds[src_key]
                else:
                    aw, ah = node_size(name, cls)
                    ax, ay = canvas_w + 50, 50 + alias_idx * (ah + 10)

                base_aw, base_ah = aw, ah
                should_nest = False
                if cls == 'COMPLEX':
                    min_w, min_h, should_nest = _complex_sizing(sid)
                    aw, ah = max(aw, min_w), max(ah, min_h)

                # Build the list of (x, y) top-left positions this species gets
                # an alias at: its curated position, plus one per hub cluster
                # target (skipping a cluster that basically coincides with the
                # curated position already).
                targets = [(ax, ay)]
                for tcx, tcy in hub_cluster_targets.get(sid, []):
                    tx, ty = tcx - aw / 2, tcy - ah / 2
                    if ((tx - ax) ** 2 + (ty - ay) ** 2) ** 0.5 > HUB_CLUSTER_DIST / 2:
                        targets.append((tx, ty))
                targets = targets[:HUB_MAX_ALIASES] if len(targets) > 1 else targets

                tag_name = ('complexSpeciesAlias' if cls == 'COMPLEX'
                            else 'speciesAlias')
                parent = csa_list if cls == 'COMPLEX' else sa_list

                for t_idx, (tx, ty) in enumerate(targets):
                    alias_id = f'sa_{alias_idx}'
                    alias_idx += 1
                    # FIX: a hub species can get several aliases here (one per
                    # cluster target) in this SAME loop pass, but should_nest
                    # (from _complex_sizing) only ever authorizes nesting into
                    # ONE instance. Only that instance (t_idx == 0) should keep
                    # the enlarged, member-fitting box size — every other
                    # target reverts to the original, un-enlarged size, since
                    # it will stay a plain opaque box with nothing drawn
                    # inside it (previously all targets shared the enlarged
                    # size, leaving repeats as large empty rectangles).
                    if cls == 'COMPLEX' and not (should_nest and t_idx == 0):
                        aw, ah = base_aw, base_ah
                    elif cls == 'COMPLEX' and should_nest and t_idx == 0:
                        aw, ah = max(base_aw, min_w), max(base_ah, min_h)
                    sid_to_aliases[sid].append((alias_id, tx + aw / 2, ty + ah / 2))
                    if t_idx == 0:
                        sid_to_alias[sid] = alias_id

                    a = etree.SubElement(parent, cd(tag_name),
                                         id=alias_id, species=sid)
                    if comp_alias_ref:
                        a.set('compartmentAlias', comp_alias_ref)
                    etree.SubElement(a, cd('activity')).text = 'inactive'
                    etree.SubElement(a, cd('bounds'),
                                     x=str(round(tx, 1)), y=str(round(ty, 1)),
                                     w=str(round(aw, 1)), h=str(round(ah, 1)))
                    etree.SubElement(a, cd('font'), size='12')
                    etree.SubElement(a, cd('view'), state='usual')
                    if cls == 'COMPLEX':
                        etree.SubElement(a, cd('backupSize'), w='0.0', h='0.0')
                        etree.SubElement(a, cd('backupView'), state='none')
                    usual = etree.SubElement(a, cd('usualView'))
                    etree.SubElement(usual, cd('innerPosition'), x='0', y='0')
                    etree.SubElement(usual, cd('boxSize'),
                                     width=str(round(aw, 1)), height=str(round(ah, 1)))
                    etree.SubElement(usual, cd('singleLine'), width='1.0')
                    etree.SubElement(usual, cd('paint'),
                                     color=CD_CLASS_COLOUR.get(cls, 'FFCCFFCC'),
                                     scheme='Color')
                    brief = etree.SubElement(a, cd('briefView'))
                    etree.SubElement(brief, cd('innerPosition'), x='0', y='0')
                    etree.SubElement(brief, cd('boxSize'), width='70', height='25')
                    etree.SubElement(brief, cd('singleLine'), width='1.0')
                    etree.SubElement(brief, cd('paint'),
                                     color=CD_CLASS_COLOUR.get(cls, 'FFCCFFCC'),
                                     scheme='Color')
                    etree.SubElement(a, cd('info'), state='empty', angle='0.0')

                    if cls == 'COMPLEX' and should_nest and t_idx == 0:
                        _emit_complex_members(alias_id, sid, tx, ty, aw, ah,
                                              sa_list, incl_list, prot_list)

                # Patch species annotation with CD extension (once per species)
                sp_ann = _ensure_annot(sp)
                _remove_cd_ext(sp_ann)
                sp_ext_el = etree.SubElement(sp_ann, cd('extension'))
                identity  = etree.SubElement(sp_ext_el, cd('speciesIdentity'))
                etree.SubElement(identity, cd('class')).text = cls
                if _is_hypothetical_set(sp):
                    etree.SubElement(identity, cd('hypothetical')).text = 'true'
                etree.SubElement(identity, cd('name')).text  = name
                if sid in species_to_ref:
                    ref_type, rid = species_to_ref[sid]
                    etree.SubElement(identity, cd(ref_type)).text = rid

            def _pick_alias(sid, ref_x, ref_y):
                """Return the alias id for `sid` closest to (ref_x, ref_y)."""
                opts = sid_to_aliases.get(sid)
                if not opts:
                    return sid_to_alias.get(sid, '')
                if len(opts) == 1 or ref_x is None:
                    return opts[0][0]
                best = min(opts, key=lambda o: (o[1] - ref_x) ** 2 + (o[2] - ref_y) ** 2)
                return best[0]

            # ── reactions: reactants, products, AND modifiers ─────────────────
            # PREVIOUSLY this loop only ever looked at <speciesReference> (i.e.
            # reactants/products) and never touched <listOfModifiers>, so every
            # catalyst/enzyme arrow in the source pathway was silently dropped.
            # It also stuffed every reactant/product into <baseReactants>/
            # <baseProducts> instead of using exactly one base + extra
            # reactantLink/productLink entries, and never emitted per-reference
            # alias annotations or editPoints. All four are fixed below.
            NS_RDF_L = "http://www.w3.org/1999/02/22-rdf-syntax-ns#"

            def _ref_alias_annotation(ref_el, alias_id):
                ref_annot = _ensure_annot(ref_el)
                _remove_cd_ext(ref_annot)
                ref_ext = etree.Element(cd('extension'))
                ref_annot.insert(0, ref_ext)
                etree.SubElement(ref_ext, cd('alias')).text = alias_id

            for rxn in all_reactions_elems:
                reactants, products, modifiers = rxn_participant_cache[rxn]

                for ref in rxn.findall(f'.//{{{NS_SBML}}}listOfReactants/'
                                       f'{{{NS_SBML}}}speciesReference'):
                    if not ref.get('sboTerm'):
                        ref.set('sboTerm', 'SBO:0000010')
                for ref in rxn.findall(f'.//{{{NS_SBML}}}listOfProducts/'
                                       f'{{{NS_SBML}}}speciesReference'):
                    if not ref.get('sboTerm'):
                        ref.set('sboTerm', 'SBO:0000011')
                for mod in rxn.findall(f'.//{{{NS_SBML}}}listOfModifiers/'
                                       f'{{{NS_SBML}}}modifierSpeciesReference'):
                    if not mod.get('sboTerm'):
                        mod.set('sboTerm', 'SBO:0000013')

                rxn_ann = _ensure_annot(rxn)
                _remove_cd_ext(rxn_ann)
                rxn_ext = etree.Element(cd('extension'))
                rxn_ann.insert(0, rxn_ext)
                etree.SubElement(rxn_ext, cd('reactionType')).text = 'STATE_TRANSITION'

                other_for = lambda focus: [s for s in (reactants + products + modifiers)
                                           if s and s != focus]

                def _centroid(sids_):
                    pts = [pt for pt in (_known_pos(s) for s in sids_) if pt]
                    if not pts:
                        return None, None
                    return (sum(p[0] for p in pts) / len(pts),
                            sum(p[1] for p in pts) / len(pts))

                base_r_sid = reactants[0] if reactants else None
                base_p_sid = products[0] if products else None

                base_r_list = etree.SubElement(rxn_ext, cd('baseReactants'))
                base_r_alias = ''
                if base_r_sid:
                    rx, ry = _centroid(other_for(base_r_sid))
                    base_r_alias = _pick_alias(base_r_sid, rx, ry)
                    br = etree.SubElement(base_r_list, cd('baseReactant'),
                                          species=base_r_sid, alias=base_r_alias)
                    etree.SubElement(br, cd('linkAnchor'), position='E')

                base_p_list = etree.SubElement(rxn_ext, cd('baseProducts'))
                base_p_alias = ''
                if base_p_sid:
                    px, py = _centroid(other_for(base_p_sid))
                    base_p_alias = _pick_alias(base_p_sid, px, py)
                    bp = etree.SubElement(base_p_list, cd('baseProduct'),
                                          species=base_p_sid, alias=base_p_alias)
                    etree.SubElement(bp, cd('linkAnchor'), position='W')

                reactant_links = etree.SubElement(rxn_ext, cd('listOfReactantLinks'))
                for sid in reactants[1:]:
                    rx, ry = _centroid(other_for(sid))
                    aid = _pick_alias(sid, rx, ry)
                    rl = etree.SubElement(reactant_links, cd('reactantLink'),
                                          reactant=sid, alias=aid)
                    rl_conn = etree.SubElement(rl, cd('connectScheme'),
                                               connectPolicy='direct')
                    rl_ld = etree.SubElement(rl_conn, cd('listOfLineDirection'))
                    etree.SubElement(rl_ld, cd('lineDirection'), index='0', value='unknown')
                    etree.SubElement(rl, cd('line'), width='1.0', color='ff000000',
                                     type='Straight')

                product_links = etree.SubElement(rxn_ext, cd('listOfProductLinks'))
                for sid in products[1:]:
                    px, py = _centroid(other_for(sid))
                    aid = _pick_alias(sid, px, py)
                    pl = etree.SubElement(product_links, cd('productLink'),
                                          product=sid, alias=aid)
                    pl_conn = etree.SubElement(pl, cd('connectScheme'),
                                               connectPolicy='direct')
                    pl_ld = etree.SubElement(pl_conn, cd('listOfLineDirection'))
                    etree.SubElement(pl_ld, cd('lineDirection'), index='0', value='unknown')
                    etree.SubElement(pl, cd('line'), width='1.0', color='ff000000',
                                     type='Straight')

                # ── editPoints: bend the main reactant→product line so it   ──
                # doesn't cut straight through unrelated nodes sitting between
                # a hub alias and its many reaction partners.
                # NOTE: CellDesigner requires listOfLineDirection to have
                # exactly (editPoints count + 1) entries — computed BEFORE
                # writing <connectScheme>, or CellDesigner throws
                # ArrayIndexOutOfBoundsException while rendering.
                # Anchor/bend points disabled: reaction lines are always
                # drawn straight (no editPoints element written), so no
                # anchor markers appear on the connecting lines.
                edit_points_str = None

                n_segments = (len(edit_points_str.split()) if edit_points_str else 0) + 1
                conn = etree.SubElement(rxn_ext, cd('connectScheme'),
                                        connectPolicy='direct', rectangleIndex='0')
                ld = etree.SubElement(conn, cd('listOfLineDirection'))
                for seg_i in range(n_segments):
                    etree.SubElement(ld, cd('lineDirection'), index=str(seg_i), value='unknown')

                if edit_points_str:
                    etree.SubElement(rxn_ext, cd('editPoints')).text = edit_points_str

                mod_list = etree.SubElement(rxn_ext, cd('listOfModification'))
                for sid in modifiers:
                    mx, my = _centroid(other_for(sid))
                    aid = _pick_alias(sid, mx, my)
                    mod_elem = etree.SubElement(
                        mod_list, cd('modification'),
                        type='CATALYSIS', modifiers=sid, aliases=aid,
                        targetLineIndex='-1,3')
                    mc = etree.SubElement(mod_elem, cd('connectScheme'),
                                          connectPolicy='direct')
                    ml = etree.SubElement(mc, cd('listOfLineDirection'))
                    etree.SubElement(ml, cd('lineDirection'), index='0', value='unknown')
                    etree.SubElement(mod_elem, cd('line'), width='1.0', color='ff000000')

                etree.SubElement(rxn_ext, cd('line'), width='1.0',
                                 color='ff000000', type='Straight')

                # Per-reference alias annotations — required once a species can
                # resolve to more than one alias, so CellDesigner (and any other
                # consumer) draws each arrow to the correct visual instance.
                for ref in rxn.findall(f'.//{{{NS_SBML}}}listOfReactants/'
                                       f'{{{NS_SBML}}}speciesReference'):
                    rsid = ref.get('species', '')
                    _ref_alias_annotation(ref, base_r_alias if rsid == base_r_sid
                                          else _pick_alias(rsid, *_centroid(other_for(rsid))))
                for ref in rxn.findall(f'.//{{{NS_SBML}}}listOfProducts/'
                                       f'{{{NS_SBML}}}speciesReference'):
                    psid = ref.get('species', '')
                    _ref_alias_annotation(ref, base_p_alias if psid == base_p_sid
                                          else _pick_alias(psid, *_centroid(other_for(psid))))
                for mod in rxn.findall(f'.//{{{NS_SBML}}}listOfModifiers/'
                                       f'{{{NS_SBML}}}modifierSpeciesReference'):
                    msid = mod.get('species', '')
                    _ref_alias_annotation(mod, _pick_alias(msid, *_centroid(other_for(msid))))

            tree.write(str(xml_path), xml_declaration=True,
                       encoding='UTF-8', pretty_print=True)
            return  # ← done; skip grid layout below

        else:
            print(f"    Source layout found but coverage too low ({coverage:.0%}), "
                  f"falling back to grid layout")
            source_layout = None

    # ── 3. Build compartment layout ───────────────────────────────────────────
    #
    # Strategy: cluster-aware square grid + iterative AABB separation.
    #
    # Biological pathway networks are almost always densely cyclic, so
    # layer/BFS/ring layouts collapse into hairballs or triangles.
    # Instead we:
    #
    #   1. Find connected components in the undirected reaction graph.
    #      Each component is a group of species that react with each other.
    #   2. Within each component, order nodes by degree (most-connected first)
    #      so hubs end up near the centre of their cluster block.
    #   3. Pack components into a near-square grid of "slots" using the actual
    #      node pixel sizes — each component occupies a rectangular block,
    #      blocks are arranged left-to-right, top-to-bottom.
    #   4. Run a fast iterative AABB separation sweep: scan all pairs, push
    #      overlapping boxes apart along the axis of minimum penetration.
    #      Repeat until no overlaps remain (guaranteed convergence: each
    #      sweep reduces total overlap area monotonically).
    #
    # This gives a compact, roughly square canvas with zero overlaps and
    # reaction-connected species clustered together.

    import math as _math
    from collections import deque

    # ── Geometry constants ────────────────────────────────────────────────────
    MARGIN     = 92
    CANVAS_TOP = 174
    NEST_PAD   = 50
    SUB_PAD    = 40
    SUB_GAP    = 60
    NODE_GAP   = 18    # clear gap between node edges

    # ── Generalized compartment classifier ────────────────────────────────
    # FIX: this used to be two hardcoded exact-name whitelists built from the
    # handful of pathways used during development, which only ever touch
    # cytosol/nucleus/ER/mitochondria/plasma-membrane compartments. Any other
    # Reactome pathway that uses different organelles — endosomes, lysosomes,
    # sarcoplasmic reticulum, cilia, sperm flagellum, Golgi, etc. — hit
    # compartments absent from both lists, which got NO 'outside' nesting
    # declaration and were silently dumped into the primary cytosol layout
    # grid. Fix: classify by keyword instead of exact name, with an explicit
    # catch-all so every non-primary compartment is always resolved to
    # exactly one of 'sub' (nested visible box — lumens/matrices) or 'hidden'
    # (degenerate off-canvas placeholder — membranes and anything else).
    def _classify_compartment(name):
        n = (name or '').lower()
        if any(k in n for k in ('lumen', 'matrix', 'nucleoplasm', 'nucleus',
                                 'intermembrane space')):
            return 'sub'
        return 'hidden'

    # (node_size is defined near the top of this function — see above —
    # so it's available to both the matched-source-layout fallback path and
    # the grid-layout algorithm below.)
    sid_to_name = {sp.get('id'): sp.get('name', sp.get('id', ''))
                   for sp in species_list}

    # ── Build undirected reaction adjacency ───────────────────────────────────
    all_rxns        = model.findall('.//sbml:reaction', namespaces={'sbml': NS_SBML})
    reaction_nbrs   = defaultdict(set)   # sid → {sid, ...}  (undirected)

    for rxn in all_rxns:
        involved = set()
        for tag, ref in (('listOfReactants', 'speciesReference'),
                         ('listOfProducts',  'speciesReference'),
                         ('listOfModifiers', 'modifierSpeciesReference')):
            for sr in rxn.findall(f'.//sbml:{tag}/sbml:{ref}',
                                  namespaces={'sbml': NS_SBML}):
                s = sr.get('species')
                if s:
                    involved.add(s)
        for a in involved:
            for b in involved:
                if a != b:
                    reaction_nbrs[a].add(b)

    # ── Classify compartments ─────────────────────────────────────────────────
    compartments   = model.findall('.//sbml:compartment', namespaces={'sbml': NS_SBML})
    comp_by_id     = {c.get('id'): c for c in compartments}
    comp_name      = {c.get('id'): c.get('name', '').lower() for c in compartments}

    sp_per_comp = defaultdict(list)
    for sp in species_list:
        sp_per_comp[sp.get('compartment', 'default')].append(sp.get('id'))

    non_default    = [c.get('id') for c in compartments if c.get('id') != 'default']
    primary_cid    = next(
        (c for c in non_default if 'cytosol' in comp_name.get(c, '')),
        max(non_default, key=lambda c: len(sp_per_comp.get(c, [])),
            default='default') if non_default else 'default'
    )
    sub_cids       = [c for c in non_default
                      if c != primary_cid
                      and _classify_compartment(comp_name.get(c, '')) == 'sub'
                      and sp_per_comp.get(c)]
    hidden_cids    = [c for c in non_default
                      if c != primary_cid
                      and _classify_compartment(comp_name.get(c, '')) == 'hidden']
    hidden_cid_set = set(hidden_cids)

    sp_for_primary = list(sp_per_comp.get(primary_cid, []))
    for hcid in hidden_cids:
        sp_for_primary.extend(sp_per_comp.get(hcid, []))
    # Also include species assigned to 'default' or unknown compartments —
    # these occur when libsbml creates a stub compartment without a name.
    accounted = set(sp_for_primary)
    for scid in sub_cids:
        accounted.update(sp_per_comp.get(scid, []))
    for cid, sids in sp_per_comp.items():
        for sid in sids:
            if sid not in accounted:
                sp_for_primary.append(sid)

    # ── FIX: declare compartment nesting via 'outside' ────────────────────────
    # Reactome's plain SBML compartment list has no 'outside' attribute at all,
    # so nothing downstream (CellDesigner, yFiles, etc.) can tell that e.g.
    # "endoplasmic reticulum lumen" or "nucleoplasm" sit *inside* "cytosol".
    # Minerva infers this containment and writes it explicitly; we do the same
    # here using the sub/hidden classification already computed above.
    # Membrane-only compartments (HIDDEN_NAMES) are anchored to a synthetic
    # 'default' compartment rather than the primary one, matching Minerva's
    # pattern of collapsing them to degenerate placeholders instead of
    # pretending they have real volume inside cytosol.
    if primary_cid != 'default':
        need_default_compartment = False
        for cid in sub_cids:
            c_el = comp_by_id.get(cid)
            if c_el is not None and not c_el.get('outside'):
                c_el.set('outside', primary_cid)
        for cid in hidden_cids:
            c_el = comp_by_id.get(cid)
            if c_el is not None and not c_el.get('outside'):
                c_el.set('outside', 'default')
                need_default_compartment = True
        # The primary compartment itself also needs an 'outside' — without
        # it, it's the only compartment with no declared containment at
        # all, which is why complexes sitting directly on it (i.e. almost
        # every top-level complex) couldn't be selected. See matching fix
        # in the SBML-Layout-package branch above for the full explanation.
        primary_el = comp_by_id.get(primary_cid)
        if primary_el is not None and not primary_el.get('outside'):
            primary_el.set('outside', 'default')
            need_default_compartment = True
        if need_default_compartment and 'default' not in comp_by_id:
            default_el = etree.SubElement(model, etree.QName(NS_SBML, 'compartment'))
            default_el.set('metaid', 'default')
            default_el.set('id', 'default')
            default_el.set('name', 'default')
            default_el.set('size', '1')
            default_el.set('units', 'volume')
            list_of_comp = model.find('.//sbml:listOfCompartments',
                                       namespaces={'sbml': NS_SBML})
            if list_of_comp is not None:
                model.remove(default_el)
                list_of_comp.append(default_el)
            comp_by_id['default'] = default_el
            compartments.append(default_el)

    # ── Core layout engine ────────────────────────────────────────────────────
    def cluster_grid_layout(sids, ox, oy):
        """
        Cluster-aware grid layout with AABB separation.
        Returns ([(sid, x, y, w, h)], actual_w, actual_h).
        (x, y) = top-left corner.
        """
        if not sids:
            return [], 0, 0

        sid_set = set(sids)
        # FIX: node_size() estimates a COMPLEX box purely from its name's
        # string length, capped at 180x56 — it has no idea how many member
        # sub-boxes the complex actually has. Downstream, complex aliases get
        # force-grown to fit their members via _complex_box_min_size() *after*
        # this function's AABB separation sweep has already finished and
        # placed every neighbour assuming the smaller, capped footprint. The
        # box then grows past its reserved space with nothing left to push
        # neighbours out of the way — producing overlap that gets worse the
        # more (and the bigger) multi-subunit complexes a pathway has.
        # Folding the same expansion in here up front means separation
        # reserves the box's true final size from the start.
        def _sized(s):
            cls = species_classes.get(s, 'SIMPLE_MOLECULE')
            w, h = node_size(sid_to_name.get(s, s), cls)
            if cls == 'COMPLEX':
                n_members = len(_complex_member_instances(s))
                min_w, min_h = _complex_box_min_size(n_members)
                w, h = max(w, min_w), max(h, min_h)
            return w, h

        sizes   = {s: _sized(s) for s in sids}

        # ── Step 1: Connected components, BFS-ordered ─────────────────────
        # Order each component via BFS from its highest-degree hub.
        # Nodes sharing reactions end up adjacent in traversal order ->
        # when laid out row-by-row they land near each other -> shorter
        # edges, fewer crossings.
        local_nbrs = {s: sid_set & reaction_nbrs[s] for s in sids}
        degree     = {s: len(local_nbrs[s]) for s in sids}

        comp_visited = set()
        components   = []

        def _bfs_ordered(start):
            order = []
            q = deque([start])
            seen = {start}
            while q:
                u = q.popleft()
                order.append(u)
                for v in sorted(local_nbrs[u] - seen, key=lambda v: -degree[v]):
                    seen.add(v); q.append(v)
            return order

        for s in sorted(sids, key=lambda v: -degree[v]):
            if s not in comp_visited:
                comp = _bfs_ordered(s)
                comp_visited.update(comp)
                components.append(comp)

        components.sort(key=len, reverse=True)

        # ── Step 2: Split large components into sub-blocks ────────────────
        # One component with 80 nodes would dominate an entire column.
        # Slice any component into chunks of MAX_SUB (preserving BFS order
        # so each chunk stays reaction-connected), then treat every chunk
        # equally in the master grid -> even distribution across the canvas.
        MAX_SUB         = 18
        TARGET_CANVAS_W = 1600
        BLOCK_GAP       = NODE_GAP * 4

        all_blocks = []
        for comp in components:
            for start in range(0, len(comp), MAX_SUB):
                all_blocks.append(comp[start: start + MAX_SUB])

        # ── Step 3: master_cols from total sub-block count ────────────────
        n_blocks    = len(all_blocks)
        master_cols = max(1, round(_math.sqrt(n_blocks)))
        col_budget  = (TARGET_CANVAS_W - (master_cols - 1) * BLOCK_GAP) / master_cols

        # ── Step 4: Lay out each sub-block row-by-row ─────────────────────
        pos         = {}
        block_rects = []

        for block in all_blocks:
            n_b   = len(block)
            avg_w = sum(sizes[s][0] for s in block) / n_b
            c_cols = max(2, min(n_b, int(col_budget / (avg_w + NODE_GAP))))

            lx, ly = 0.0, 0.0
            row_h  = 0
            col_i  = 0
            nodes_in_block = []
            for s in block:
                w, h = sizes[s]
                nodes_in_block.append((s, lx, ly, w, h))
                lx   += w + NODE_GAP
                row_h = max(row_h, h)
                col_i += 1
                if col_i >= c_cols:
                    lx = 0.0; ly += row_h + NODE_GAP; row_h = 0; col_i = 0
            ly += row_h

            bw = max(nb[1] + nb[3] for nb in nodes_in_block) if nodes_in_block else 0
            block_rects.append((bw, ly, nodes_in_block))

        # ── Step 5: Place sub-blocks into master grid ─────────────────────
        cur_bx = ox; cur_by = oy; row_bh = 0; block_col = 0
        for bw, bh, nodes_in_block in block_rects:
            for s, lx_rel, ly_rel, w, h in nodes_in_block:
                pos[s] = [cur_bx + lx_rel + w / 2,
                          cur_by + ly_rel + h / 2]
            row_bh    = max(row_bh, bh)
            cur_bx   += bw + BLOCK_GAP
            block_col += 1
            if block_col >= master_cols:
                cur_bx = ox; cur_by += row_bh + NODE_GAP * 3
                row_bh = 0; block_col = 0

        # ── Step 3: AABB separation sweep ────────────────────────────────
        # Iterative push-apart. Each pass pushes overlapping pairs apart
        # along the axis of minimum penetration, moving BOTH nodes equally.
        # Shuffling order each pass breaks symmetry and ensures convergence.
        import random as _rand
        _rng    = _rand.Random(42)
        sid_list = list(sids)
        for _sweep in range(400):
            moved = False
            _rng.shuffle(sid_list)
            for i in range(len(sid_list)):
                si = sid_list[i]
                xi, yi = pos[si];  wi, hi = sizes[si]
                for j in range(i + 1, len(sid_list)):
                    sj = sid_list[j]
                    xj, yj = pos[sj];  wj, hj = sizes[sj]
                    dx    = xi - xj
                    dy    = yi - yj
                    ov_x  = (wi + wj) / 2 + NODE_GAP - abs(dx)
                    ov_y  = (hi + hj) / 2 + NODE_GAP - abs(dy)
                    if ov_x > 0 and ov_y > 0:
                        moved = True
                        if ov_x <= ov_y:
                            push = ov_x / 2 + 2
                            fx   = _math.copysign(push, dx) if dx != 0 else push
                            pos[si][0] += fx
                            pos[sj][0] -= fx
                        else:
                            push = ov_y / 2 + 2
                            fy   = _math.copysign(push, dy) if dy != 0 else push
                            pos[si][1] += fy
                            pos[sj][1] -= fy
            if not moved:
                break

        # ── Step 4: Normalise so top-left == (ox, oy) ────────────────────
        min_lx = min(pos[s][0] - sizes[s][0] / 2 for s in sids)
        min_ty = min(pos[s][1] - sizes[s][1] / 2 for s in sids)
        dx0    = ox - min_lx
        dy0    = oy - min_ty
        for s in pos:
            pos[s][0] += dx0
            pos[s][1] += dy0

        positions = []
        for s in sids:
            cx_f, cy_f = pos[s];  w, h = sizes[s]
            positions.append((s, cx_f - w / 2, cy_f - h / 2, w, h))

        actual_w = max(p[1] + p[3] for p in positions) - ox
        actual_h = max(p[2] + p[4] for p in positions) - oy
        return positions, actual_w, actual_h

    # ── Run layout per compartment ────────────────────────────────────────────
    comp_bounds       = {}
    species_alias_pos = {}

    prim_sp_ox = MARGIN + NEST_PAD
    prim_sp_oy = CANVAS_TOP + NEST_PAD + 20

    posns, prim_sp_w, prim_sp_h = cluster_grid_layout(
        sp_for_primary, prim_sp_ox, prim_sp_oy)
    for sid, ax, ay, aw, ah in posns:
        species_alias_pos[sid] = (ax, ay, aw, ah)

    prim_w_species = prim_sp_w + 2 * NEST_PAD

    # Sub-compartments stacked to the right
    sub_col_x = MARGIN + NEST_PAD + prim_sp_w + SUB_GAP
    sub_col_y = CANVAS_TOP + NEST_PAD + 20
    sub_col_w = 0

    for scid in sub_cids:
        sub_sids = sp_per_comp.get(scid, [])
        posns, sw, sh = cluster_grid_layout(
            sub_sids, sub_col_x + SUB_PAD, sub_col_y + SUB_PAD)
        for sid, ax, ay, aw, ah in posns:
            species_alias_pos[sid] = (ax, ay, aw, ah)
        sub_w = max(sw + 2 * SUB_PAD, 300)
        sub_h = max(sh + 2 * SUB_PAD + 20, 200)
        comp_bounds[scid] = (sub_col_x, sub_col_y, sub_w, sub_h)
        sub_col_y += sub_h + SUB_GAP
        sub_col_w  = max(sub_col_w, sub_w)

    total_sub_h = sub_col_y - (CANVAS_TOP + NEST_PAD + 20) if sub_cids else 0
    prim_w = (prim_w_species
              + (sub_col_w + SUB_GAP if sub_cids else 0)
              + NEST_PAD)
    prim_h = max(prim_sp_h + 2 * NEST_PAD + 20,
                 total_sub_h + 2 * NEST_PAD + 20,
                 400)
    comp_bounds[primary_cid] = (MARGIN, CANVAS_TOP, prim_w, prim_h)

    canvas_w = max(MARGIN + prim_w + MARGIN, 1200)
    canvas_h = max(CANVAS_TOP + prim_h + MARGIN, 800)

    # ── 4. Build model-level annotation / extension ──────────────────────────
    for annot in model.findall('./sbml:annotation', namespaces={'sbml': NS_SBML}):
        model.remove(annot)
    new_annot = etree.Element('annotation')
    model.insert(0, new_annot)
    ext = etree.SubElement(new_annot, cd('extension'))
    etree.SubElement(ext, cd('modelVersion')).text = '4.0'
    etree.SubElement(ext, cd('modelDisplay'),
                     sizeX=str(int(canvas_w)), sizeY=str(int(canvas_h)))
    incl_list = etree.SubElement(ext, cd('listOfIncludedSpecies'))

    # ── 5. Compartment aliases ────────────────────────────────────────────────
    # Only emit aliases for compartments that have a real visible bounding box
    # (primary + sub-compartments).  Hidden membrane/boundary compartments and
    # any compartment with no species are silently dropped — CellDesigner still
    # renders their species correctly because the species alias carries a
    # compartmentAlias reference that points to the primary box.
    comp_aliases     = {}
    comp_alias_list  = etree.SubElement(ext, cd('listOfCompartmentAliases'))

    visible_cids = {cid for cid in comp_bounds
                    if cid not in hidden_cid_set}

    for i, comp in enumerate(compartments):
        cid = comp.get('id')
        if cid not in visible_cids:
            # Map species in this compartment to primary alias (set below)
            comp_aliases[cid] = None   # resolved later
            continue

        calid = f'ca{i+1}'
        comp_aliases[cid] = calid
        bx, by, bw, bh = comp_bounds[cid]
        np_x = bx + 50
        np_y = by + bh - 15

        ca = etree.SubElement(comp_alias_list, cd('compartmentAlias'),
                              id=calid, compartment=cid)
        etree.SubElement(ca, cd('class')).text = 'SQUARE'
        etree.SubElement(ca, cd('bounds'),
                         x=str(round(bx, 1)), y=str(round(by, 1)),
                         w=str(round(bw, 1)), h=str(round(bh, 1)))
        etree.SubElement(ca, cd('namePoint'),
                         x=str(round(np_x, 1)), y=str(round(np_y, 1)))
        etree.SubElement(ca, cd('doubleLine'),
                         thickness='12.0', outerWidth='2.0', innerWidth='1.0')
        etree.SubElement(ca, cd('paint'), color='FFCCCC00', scheme='Color')

    # Resolve None aliases → primary compartment alias
    primary_calid = comp_aliases.get(primary_cid, 'ca1')
    for cid in list(comp_aliases):
        if comp_aliases[cid] is None:
            comp_aliases[cid] = primary_calid

    # ── Colours ───────────────────────────────────────────────────────────────
    CD_CLASS_COLOUR = {
        'PROTEIN':         'FFCCFFCC',
        'GENE':            'FFCCFFCC',
        'RNA':             'FFCCFFCC',
        'COMPLEX':         'FFF7F7F7',
        'SIMPLE_MOLECULE': 'FFCCFF66',
        'DEGRADED':        'FFCCCCCC',
        'PHENOTYPE':       'FFFFCCCC',
        'RECEPTOR':        'FFCCFFCC',
        'ION_CHANNEL':     'FFCCFFCC',
        'DRUG':            'FFCCCCFF',
        'UNKNOWN':         'FFCCCCCC',
    }

    # ── 7. Complex species aliases ────────────────────────────────────────────
    complex_species = [sid for sid, cls in species_classes.items() if cls == 'COMPLEX']
    simple_species  = [sid for sid, cls in species_classes.items() if cls != 'COMPLEX']
    alias_of = {}
    complex_alias_list = etree.SubElement(ext, cd('listOfComplexSpeciesAliases'))
    # Created here (not at its original later spot) so nested member boxes
    # can be added to it while we're still inside the complex-alias loop
    # below; tree position is unaffected since it's appended right away.
    species_alias_list = etree.SubElement(ext, cd('listOfSpeciesAliases'))
    # Likewise pre-built but left unattached until its original spot (§8b)
    # so complex members can register a shared <protein> entry as they're
    # drawn, without disturbing the extension's element order.
    _prot_list_pending = etree.Element(cd('listOfProteins'))
    for idx, sid in enumerate(complex_species):
        sp_elem = next((s for s in species_list if s.get('id') == sid), None)
        comp_id = sp_elem.get('compartment') if sp_elem is not None else None
        # Species in hidden compartments map to primary compartment alias
        vis_cid = primary_cid if comp_id in hidden_cid_set else comp_id
        calid   = comp_aliases.get(vis_cid, comp_aliases.get(comp_id, 'ca1'))
        aid     = f'csa{idx+1}'
        alias_of[sid] = aid
        ax, ay, aw, ah = species_alias_pos.get(sid, (50, 50, 120, 40))
        min_w, min_h, should_nest = _complex_sizing(sid)
        aw, ah = max(aw, min_w), max(ah, min_h)
        csa = etree.SubElement(complex_alias_list, cd('complexSpeciesAlias'),
                               id=aid, species=sid, compartmentAlias=calid)
        etree.SubElement(csa, cd('activity')).text = 'inactive'
        etree.SubElement(csa, cd('bounds'),
                         x=str(round(ax, 1)), y=str(round(ay, 1)),
                         w=str(round(aw, 1)), h=str(round(ah, 1)))
        etree.SubElement(csa, cd('font'), size='12')
        etree.SubElement(csa, cd('view'), state='usual')
        etree.SubElement(csa, cd('backupSize'), w='0.0', h='0.0')
        etree.SubElement(csa, cd('backupView'), state='none')
        usual = etree.SubElement(csa, cd('usualView'))
        etree.SubElement(usual, cd('innerPosition'), x='0', y='0')
        etree.SubElement(usual, cd('boxSize'), width=str(round(aw,1)), height=str(round(ah,1)))
        etree.SubElement(usual, cd('singleLine'), width='1.0')
        etree.SubElement(usual, cd('paint'), color='FFCCFFFF', scheme='Color')
        brief = etree.SubElement(csa, cd('briefView'))
        etree.SubElement(brief, cd('innerPosition'), x='0', y='0')
        etree.SubElement(brief, cd('boxSize'), width=str(round(aw,1)), height=str(round(ah,1)))
        etree.SubElement(brief, cd('singleLine'), width='1.0')
        etree.SubElement(brief, cd('paint'), color='FFCCFFFF', scheme='Color')

        if should_nest:
            _emit_complex_members(aid, sid, ax, ay, aw, ah,
                                  species_alias_list, incl_list, _prot_list_pending)

    # ── 8. Simple species aliases ─────────────────────────────────────────────
    for idx, sid in enumerate(simple_species):
        sp_elem = next((s for s in species_list if s.get('id') == sid), None)
        comp_id = sp_elem.get('compartment') if sp_elem is not None else None
        # Species in hidden compartments map to primary compartment alias
        vis_cid = primary_cid if comp_id in hidden_cid_set else comp_id
        calid   = comp_aliases.get(vis_cid, comp_aliases.get(comp_id, 'ca1'))
        aid     = f'sa{idx+1}'
        alias_of[sid] = aid
        ax, ay, aw, ah = species_alias_pos.get(sid, (50, 50, 80, 28))
        sp_cls   = species_classes.get(sid, 'SIMPLE_MOLECULE')
        sp_color = CD_CLASS_COLOUR.get(sp_cls, 'FFCCFF66')
        sa = etree.SubElement(species_alias_list, cd('speciesAlias'),
                              id=aid, species=sid, compartmentAlias=calid)
        etree.SubElement(sa, cd('activity')).text = 'inactive'
        etree.SubElement(sa, cd('bounds'),
                         x=str(round(ax, 1)), y=str(round(ay, 1)),
                         w=str(round(aw, 1)), h=str(round(ah, 1)))
        etree.SubElement(sa, cd('font'), size='12')
        etree.SubElement(sa, cd('view'), state='usual')
        usual = etree.SubElement(sa, cd('usualView'))
        etree.SubElement(usual, cd('innerPosition'), x='0', y='0')
        etree.SubElement(usual, cd('boxSize'), width=str(round(aw,1)), height=str(round(ah,1)))
        etree.SubElement(usual, cd('singleLine'), width='1.0')
        etree.SubElement(usual, cd('paint'), color=sp_color, scheme='Color')
        brief = etree.SubElement(sa, cd('briefView'))
        etree.SubElement(brief, cd('innerPosition'), x='0', y='0')
        etree.SubElement(brief, cd('boxSize'), width=str(round(aw,1)), height=str(round(ah,1)))
        etree.SubElement(brief, cd('singleLine'), width='1.0')
        etree.SubElement(brief, cd('paint'), color=sp_color, scheme='Color')

    # ── 8b. Reference lists (proteins / genes / RNAs) — after alias lists ────
    # Attach the listOfProteins container we pre-built earlier (§7) so any
    # per-complex-member <protein> entries added along the way are included,
    # then append the regular top-level protein species as before.
    list_of_proteins = _prot_list_pending
    ext.append(list_of_proteins)
    for rid, name in protein_entries.items():
        etree.SubElement(list_of_proteins, cd('protein'),
                         id=rid, name=name, type='GENERIC')

    list_of_genes = etree.SubElement(ext, cd('listOfGenes'))
    for rid, name in gene_entries.items():
        etree.SubElement(list_of_genes, cd('gene'),
                         id=rid, name=name, type='GENE')

    list_of_rnas = etree.SubElement(ext, cd('listOfRNAs'))
    for rid, name in rna_entries.items():
        etree.SubElement(list_of_rnas, cd('RNA'),
                         id=rid, name=name, type='RNA')

    etree.SubElement(ext, cd('listOfAntisenseRNAs'))

    # ── 9. Species identity annotations ──────────────────────────────────────
    for sp in species_list:
        sid = sp.get('id')
        cls = species_classes[sid]
        annot = _ensure_annot(sp)
        _remove_cd_ext(annot)

        # cd:extension must be FIRST child of annotation (CellDesigner requirement)
        sp_ext   = etree.Element(cd('extension'))
        annot.insert(0, sp_ext)
        identity = etree.SubElement(sp_ext, cd('speciesIdentity'))
        etree.SubElement(identity, cd('class')).text = cls
        if _is_hypothetical_set(sp):
            etree.SubElement(identity, cd('hypothetical')).text = 'true'

        if sid in species_to_ref:
            ref_tag, rid = species_to_ref[sid]
            etree.SubElement(identity, cd(ref_tag)).text = rid

        # <name> is required for ALL classes — CellDesigner uses it as the
        # node label regardless of whether a proteinReference also exists.
        etree.SubElement(identity, cd('name')).text = sp.get('name', sid)

        etree.SubElement(sp_ext, cd('positionToCompartment')).text = 'inside'

    # ── 10. Reaction annotations ──────────────────────────────────────────────
    reactions = model.findall('.//sbml:reaction', namespaces={'sbml': NS_SBML})
    for rxn in reactions:
        reactants = [r.get('species') for r in rxn.findall(
            './/sbml:listOfReactants/sbml:speciesReference',
            namespaces={'sbml': NS_SBML})]
        products  = [r.get('species') for r in rxn.findall(
            './/sbml:listOfProducts/sbml:speciesReference',
            namespaces={'sbml': NS_SBML})]
        modifiers = [m.get('species') for m in rxn.findall(
            './/sbml:listOfModifiers/sbml:modifierSpeciesReference',
            namespaces={'sbml': NS_SBML})]

        for ref in rxn.findall('.//sbml:listOfReactants/sbml:speciesReference',
                               namespaces={'sbml': NS_SBML}):
            if not ref.get('sboTerm'): ref.set('sboTerm', 'SBO:0000010')
        for ref in rxn.findall('.//sbml:listOfProducts/sbml:speciesReference',
                               namespaces={'sbml': NS_SBML}):
            if not ref.get('sboTerm'): ref.set('sboTerm', 'SBO:0000011')
        for mod in rxn.findall('.//sbml:listOfModifiers/sbml:modifierSpeciesReference',
                               namespaces={'sbml': NS_SBML}):
            if not mod.get('sboTerm'): mod.set('sboTerm', 'SBO:0000013')

        r_cls = [species_classes.get(s, 'SIMPLE_MOLECULE') for s in reactants]
        p_cls = [species_classes.get(s, 'SIMPLE_MOLECULE') for s in products]
        if 'GENE' in r_cls and 'RNA' in p_cls:
            rtype = 'TRANSCRIPTION'
        elif 'RNA' in r_cls and 'PROTEIN' in p_cls:
            rtype = 'TRANSLATION'
        elif 'PROTEIN' in r_cls and 'PROTEIN' in p_cls:
            rtype = 'STATE_TRANSITION'
        elif reactants and products:
            rtype = 'STATE_TRANSITION'
        else:
            rtype = 'TRANSITION'

        annot = _ensure_annot(rxn)
        _remove_cd_ext(annot)

        # cd:extension must be FIRST child of annotation
        rxn_ext = etree.Element(cd('extension'))
        annot.insert(0, rxn_ext)
        etree.SubElement(rxn_ext, cd('reactionType')).text = rtype

        # CellDesigner requires EXACTLY one baseReactant and one baseProduct.
        # Additional reactants/products go into listOfReactantLinks/listOfProductLinks.
        reactants_clean = [s for s in reactants if s]
        products_clean  = [s for s in products  if s]

        base_r_list = etree.SubElement(rxn_ext, cd('baseReactants'))
        base_r_sid  = reactants_clean[0] if reactants_clean else None
        if base_r_sid:
            etree.SubElement(base_r_list, cd('baseReactant'),
                             species=base_r_sid,
                             alias=alias_of.get(base_r_sid, f'sa_unknown_{base_r_sid}'))

        base_p_list = etree.SubElement(rxn_ext, cd('baseProducts'))
        base_p_sid  = products_clean[0] if products_clean else None
        if base_p_sid:
            etree.SubElement(base_p_list, cd('baseProduct'),
                             species=base_p_sid,
                             alias=alias_of.get(base_p_sid, f'sa_unknown_{base_p_sid}'))

        # Extra reactants → listOfReactantLinks
        reactant_links = etree.SubElement(rxn_ext, cd('listOfReactantLinks'))
        for sid in reactants_clean[1:]:
            aid = alias_of.get(sid, f'sa_unknown_{sid}')
            rl = etree.SubElement(reactant_links, cd('reactantLink'),
                                  reactant=sid, alias=aid)
            rl_conn = etree.SubElement(rl, cd('connectScheme'),
                                       connectPolicy='square')
            rl_ld = etree.SubElement(rl_conn, cd('listOfLineDirection'))
            etree.SubElement(rl_ld, cd('lineDirection'), index='0', value='unknown')
            etree.SubElement(rl, cd('line'), width='1.0', color='ff000000',
                             type='Straight')

        # Extra products → listOfProductLinks
        product_links = etree.SubElement(rxn_ext, cd('listOfProductLinks'))
        for sid in products_clean[1:]:
            aid = alias_of.get(sid, f'sa_unknown_{sid}')
            pl = etree.SubElement(product_links, cd('productLink'),
                                  product=sid, alias=aid)
            pl_conn = etree.SubElement(pl, cd('connectScheme'),
                                       connectPolicy='square')
            pl_ld = etree.SubElement(pl_conn, cd('listOfLineDirection'))
            etree.SubElement(pl_ld, cd('lineDirection'), index='0', value='unknown')
            etree.SubElement(pl, cd('line'), width='1.0', color='ff000000',
                             type='Straight')

        # connectPolicy='square' = orthogonal routing in CellDesigner
        # (straight lines require 'direct'; 'square' forces right-angle bends)
        conn = etree.SubElement(rxn_ext, cd('connectScheme'),
                                connectPolicy='square', rectangleIndex='0')
        ld = etree.SubElement(conn, cd('listOfLineDirection'))
        etree.SubElement(ld, cd('lineDirection'), index='0', value='unknown')
        etree.SubElement(rxn_ext, cd('listOfModification'))
        etree.SubElement(rxn_ext, cd('line'), width='1.0', color='ff000000',
                         type='Straight')

        # Populate listOfModification with catalysts/inhibitors
        mod_list = rxn_ext.find(f'{{{NS_CD}}}listOfModification')
        for sid in modifiers:
            if not sid: continue
            aid = alias_of.get(sid, f'sa_unknown_{sid}')
            mod_elem = etree.SubElement(
                mod_list, cd('modification'),
                type='CATALYSIS', modifiers=sid, aliases=aid,
                targetLineIndex='-1,3')
            mc = etree.SubElement(mod_elem, cd('connectScheme'),
                                  connectPolicy='square')
            ml = etree.SubElement(mc, cd('listOfLineDirection'))
            etree.SubElement(ml, cd('lineDirection'), index='0', value='unknown')
            etree.SubElement(mod_elem, cd('line'), width='1.0', color='ff000000')

        for ref in rxn.findall('.//sbml:listOfReactants/sbml:speciesReference',
                               namespaces={'sbml': NS_SBML}):
            sid = ref.get('species')
            ref_annot = _ensure_annot(ref)
            _remove_cd_ext(ref_annot)
            ref_ext = etree.Element(cd('extension'))
            ref_annot.insert(0, ref_ext)
            etree.SubElement(ref_ext, cd('alias')).text = alias_of.get(sid, '')

        for ref in rxn.findall('.//sbml:listOfProducts/sbml:speciesReference',
                               namespaces={'sbml': NS_SBML}):
            sid = ref.get('species')
            ref_annot = _ensure_annot(ref)
            _remove_cd_ext(ref_annot)
            ref_ext = etree.Element(cd('extension'))
            ref_annot.insert(0, ref_ext)
            etree.SubElement(ref_ext, cd('alias')).text = alias_of.get(sid, '')

        for mod in rxn.findall('.//sbml:listOfModifiers/sbml:modifierSpeciesReference',
                               namespaces={'sbml': NS_SBML}):
            sid = mod.get('species')
            mod_annot = _ensure_annot(mod)
            _remove_cd_ext(mod_annot)
            mod_ext = etree.SubElement(mod_annot, cd('extension'))
            etree.SubElement(mod_ext, cd('alias')).text = alias_of.get(sid, '')

    # ── 11. Misc lists (order matches Minerva's model extension) ─────────────
    etree.SubElement(ext, cd('listOfGroups'))
    layers = etree.SubElement(ext, cd('listOfLayers'))
    etree.SubElement(layers, cd('layer'),
                     id='1', name='pathways', locked='false', visible='false')
    etree.SubElement(ext, cd('listOfBlockDiagrams'))

    # ── 12. metaid on ALL elements — required for CellDesigner AutoLayout ────
    # AutoLayout indexes every element by metaid. Missing metaids on
    # speciesReference elements cause ArrayIndexOutOfBoundsException: -1.
    _mid = [0]
    def _ensure_metaid(elem, prefix):
        if not elem.get('metaid'):
            _mid[0] += 1
            elem.set('metaid', f'{prefix}_{_mid[0]}')

    for e in model.findall('.//sbml:compartment', namespaces={'sbml': NS_SBML}):
        _ensure_metaid(e, 'c')
    for e in model.findall('.//sbml:species', namespaces={'sbml': NS_SBML}):
        _ensure_metaid(e, 's')
    for rxn in model.findall('.//sbml:reaction', namespaces={'sbml': NS_SBML}):
        _ensure_metaid(rxn, 'r')
        for ref in rxn.findall('.//sbml:speciesReference',
                               namespaces={'sbml': NS_SBML}):
            _ensure_metaid(ref, 'sr')
        for ref in rxn.findall('.//sbml:modifierSpeciesReference',
                               namespaces={'sbml': NS_SBML}):
            _ensure_metaid(ref, 'mr')

    # ── 13. Write with xmlns:celldesigner on root <sbml> ─────────────────────
    nsmap    = {None: NS_SBML, 'celldesigner': NS_CD}
    new_root = etree.Element(etree.QName(NS_SBML, 'sbml'), nsmap=nsmap)
    for attr, val in root.attrib.items():
        new_root.set(attr, val)
    for child in list(root):
        new_root.append(child)
    etree.ElementTree(new_root).write(
        str(xml_path), xml_declaration=True, encoding='UTF-8', pretty_print=True
    )
    print(f"    CellDesigner annotations added "
          f"({len(species_list)} species, {len(reactions)} reactions, "
          f"{len(compartments)} compartments).")


# ══════════════════════════════════════════════════════════════════════════════
# SBGN PRE-PROCESSING
# ══════════════════════════════════════════════════════════════════════════════
def _sbgn_preprocess(input_path: Path, output_path: Path):
    parser = etree.XMLParser(remove_blank_text=True)
    tree = etree.parse(str(input_path), parser)
    root = tree.getroot()
    ns = root.tag.split("}")[0][1:] if "}" in root.tag else ""
    pfx = f"{{{ns}}}" if ns else ""

    id_to_glyph = {}
    port_to_glyph = {}
    for g in root.iter(f"{pfx}glyph"):
        gid = g.get("id")
        if gid:
            id_to_glyph[gid] = g
        for p in g.findall(f"{pfx}port"):
            pid = p.get("id")
            if pid:
                port_to_glyph[pid] = gid

    def resolve(ref):
        return port_to_glyph.get(ref, ref)

    cons = defaultdict(int)
    prod = defaultdict(int)
    proc_classes = {"association", "dissociation", "process",
                    "omitted process", "uncertain process"}

    for arc in root.iter(f"{pfx}arc"):
        cls = arc.get("class", "")
        src = resolve(arc.get("source", ""))
        tgt = resolve(arc.get("target", ""))
        if cls == "consumption" and tgt in id_to_glyph:
            if id_to_glyph[tgt].get("class") in proc_classes:
                cons[tgt] += 1
        elif cls == "production" and src in id_to_glyph:
            if id_to_glyph[src].get("class") in proc_classes:
                prod[src] += 1

    fixes = 0
    for g in root.iter(f"{pfx}glyph"):
        gid = g.get("id", "")
        if g.get("class") == "association" and cons.get(gid, 0) != 2:
            g.set("class", "process")
            fixes += 1
        elif g.get("class") == "dissociation" and prod.get(gid, 0) != 2:
            g.set("class", "process")
            fixes += 1

    if fixes:
        print(f"    SBGN pre-processor: rewrote {fixes} malformed glyph(s) as 'process'")

    tree.write(str(output_path), xml_declaration=True, encoding="UTF-8", pretty_print=True)


# ══════════════════════════════════════════════════════════════════════════════
# SBGN → CellDesigner
# ══════════════════════════════════════════════════════════════════════════════
def _java_base_command():
    cmd = ["java"]
    if get_java_major_version() >= 9:
        cmd.extend([
            "--add-opens", "java.base/sun.misc=ALL-UNNAMED",
            "--add-opens", "java.base/java.lang=ALL-UNNAMED",
        ])
    return cmd


def sbgn_to_celldesigner(input_path: Path, output_path: Path):
    print(f"  Converting SBGN → CellDesigner ...")
    tmp_in = TMP_DIR / (input_path.stem + "_pre.sbgn")
    _sbgn_preprocess(input_path, tmp_in)

    cmd = _java_base_command()
    cmd.extend([
        "-cp", classpath(),
        SBGN_TO_CD_CLASS,
        "-i", str(tmp_in),
        "-o", str(output_path),
    ])

    result = subprocess.run(cmd, capture_output=True, text=True)
    tmp_in.unlink(missing_ok=True)

    if result.returncode != 0:
        raise RuntimeError(
            f"cd2sbgnml failed (exit {result.returncode}):\n{result.stderr}"
        )

    postprocess(output_path)


def celldesigner_to_sbgn(input_path: Path, output_path: Path):
    print(f"  Converting CellDesigner → SBGN ...")
    cmd = _java_base_command()
    cmd.extend([
        "-cp", classpath(),
        CD_TO_SBGN_CLASS,
        "-i", str(input_path),
        "-o", str(output_path),
    ])
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(f"cd2sbgnml failed:\n{result.stderr.strip()[-400:]}")


# ══════════════════════════════════════════════════════════════════════════════
# SBML → CellDesigner  (direct: libsbml L2V4 → Python annotation builder)
# No sbfc jar needed. Compartments are fully preserved because we never pass
# through SBGN (which flattens everything into a single compartment).
# ══════════════════════════════════════════════════════════════════════════════
def sbml_to_celldesigner(input_path: Path, output_path: Path):
    print(f"  Converting SBML → CellDesigner (direct L2V4 + Python builder) ...")

    # ── FIX: capture the standard SBML Layout package BEFORE it's stripped ──
    # Reactome ships coordinates via <layout:listOfLayouts>, not embedded
    # CellDesigner XML. The stripPackage("layout") call a few lines down
    # was silently discarding this data before anything downstream ever
    # got a chance to read it — including per-species multiple glyphs
    # (hub duplication) and real per-reaction curve points (editPoints).
    layout_pkg = _extract_sbml_layout_package(input_path)
    if layout_pkg is not None:
        print(f"    Found SBML Layout package: "
              f"{len(layout_pkg['species_glyphs'])} species glyphs, "
              f"{len(layout_pkg['rxn_glyphs'])} reaction glyphs, "
              f"{len(layout_pkg['comp_glyphs'])} compartment glyphs")

    reader = libsbml.SBMLReader()
    doc    = reader.readSBMLFromFile(str(input_path))

    if doc.getNumErrors(libsbml.LIBSBML_SEV_FATAL) > 0:
        doc.printErrors()
        raise RuntimeError("SBML file has fatal parse errors.")

    level, version = doc.getLevel(), doc.getVersion()

    if level == 3:
        print(f"    Stripping L3 packages from L{level}V{version} ...")
        for pkg in L3_PACKAGES:
            props = libsbml.ConversionProperties()
            props.addOption("stripPackage", True)
            props.addOption("package", pkg)
            doc.convert(props)
        ok = doc.setLevelAndVersion(2, 4, False)
        if not ok or doc.getLevel() != 2:
            raise RuntimeError(
                "Could not downgrade to SBML L2V4.\n"
                "Try re-exporting from the source tool as SBML L2V4 directly."
            )
        print(f"    Downgraded to L2V4 ✓")
    elif level != 2 or version != 4:
        doc.setLevelAndVersion(2, 4, False)

    n_err = doc.getNumErrors(libsbml.LIBSBML_SEV_ERROR)
    if n_err:
        print(f"    ⚠ {n_err} non-fatal error(s) after conversion (writing anyway)")

    writer = libsbml.SBMLWriter()
    if not writer.writeSBMLToFile(doc, str(output_path)):
        raise RuntimeError(f"libsbml failed to write: {output_path}")

    print(f"    Written as SBML L{doc.getLevel()}V{doc.getVersion()}")

    # Apply text-level fixes then build full CellDesigner annotations in Python.
    # Pass both the original input_path (for embedded-CellDesigner sources)
    # and the extracted Layout package (for Reactome-style sources) so
    # _add_celldesigner_annotations can pick whichever is actually present.
    postprocess(output_path, source_path=input_path, layout_pkg=layout_pkg)
    print(f"    CellDesigner annotations built directly from SBML source ✓")



# ══════════════════════════════════════════════════════════════════════════════
# GPML → CellDesigner
# WikiPathways GPML files are converted by:
#   1. Parsing the GPML directly with lxml to extract DataNodes, Interactions
#   2. Mapping GPML types to CellDesigner classes
#   3. Building a valid CellDesigner SBML L2V4 from scratch
# No external API or Java needed.
# ══════════════════════════════════════════════════════════════════════════════

def gpml_to_celldesigner(input_path: Path, output_path: Path):
    """Convert a WikiPathways GPML file to CellDesigner XML.

    Handles both simple GPML (DataNode→DataNode interactions) and the MIM
    (Molecular Interaction Map) notation used by pathways like WP3635, where
    empty Labels act as reaction hubs connected via self-loops and Anchors.
    """
    print(f"  Converting GPML → CellDesigner ...")

    NS_GPML = "http://pathvisio.org/GPML/2013a"
    NS_SBML = "http://www.sbml.org/sbml/level2/version4"
    NS_CD   = "http://www.sbml.org/2001/ns/celldesigner"
    NS_RDF  = "http://www.w3.org/1999/02/22-rdf-syntax-ns#"
    NS_BQ   = "http://biomodels.net/biology-qualifiers/"

    try:
        tree = etree.parse(str(input_path))
        root = tree.getroot()
    except Exception as e:
        raise RuntimeError(f"Failed to parse GPML: {e}")

    ns  = root.tag.split('}')[0][1:] if '}' in root.tag else NS_GPML
    pfx = f"{{{ns}}}" if ns else ""

    pathway_name = root.get('Name', input_path.stem)
    board_w = float(root.get('BoardWidth',  '800'))
    board_h = float(root.get('BoardHeight', '600'))

    GPML_TYPE_TO_CD = {
        'GeneProduct':    'PROTEIN',
        'Protein':        'PROTEIN',
        'Rna':            'RNA',
        'Metabolite':     'SIMPLE_MOLECULE',
        'SmallMolecule':  'SIMPLE_MOLECULE',
        'Complex':        'COMPLEX',
        'Pathway':        'PHENOTYPE',
        'Unknown':        'UNKNOWN',
        'GeneProductSet': 'COMPLEX',
    }
    CD_COLOUR = {
        'PROTEIN':         'FFCCFFCC',
        'RNA':             'FFCCFFCC',
        'GENE':            'FFCCFFCC',
        'SIMPLE_MOLECULE': 'FFCCFF66',
        'COMPLEX':         'FFF7F7F7',
        'PHENOTYPE':       'FFFFCCCC',
        'DEGRADED':        'FFCCCCCC',
        'UNKNOWN':         'FFCCCCCC',
    }

    # ── Build a full GraphId -> element lookup ────────────────────────────────
    all_ids = {}
    for elem in root.iter():
        gid = elem.get('GraphId')
        if gid:
            all_ids[gid] = elem

    # ── Collect DataNodes ─────────────────────────────────────────────────────
    data_nodes = []
    for dn in root.iter(f'{pfx}DataNode'):
        gid   = dn.get('GraphId', '')
        label = dn.get('TextLabel', '').strip().replace('\n', ' ')
        dtype = dn.get('Type', 'Unknown')
        cd_cls = GPML_TYPE_TO_CD.get(dtype, 'SIMPLE_MOLECULE')
        gr = dn.find(f'{pfx}Graphics'); gr = gr if gr is not None else dn.find('Graphics')
        cx = float(gr.get('CenterX', 100)) if gr is not None else 100.0
        cy = float(gr.get('CenterY', 100)) if gr is not None else 100.0
        w  = float(gr.get('Width',    80))  if gr is not None else 80.0
        h  = float(gr.get('Height',   25))  if gr is not None else 25.0
        xref = dn.find(f'{pfx}Xref'); xref = xref if xref is not None else dn.find('Xref')
        db  = (xref.get('Database', '') if xref is not None else '').lower()
        eid =  xref.get('ID', '')         if xref is not None else ''
        miriam = ''
        if db and eid:
            db_map = {
                'entrez gene':      'ncbigene',
                'ncbigene':         'ncbigene',
                'uniprot':          'uniprot',
                'uniprot-trembl':   'uniprot',
                'uniprot/trembl':   'uniprot',
                'chebi':            'obo.chebi',
                'hmdb':             'hmdb',
                'ensembl':          'ensembl',
                'hgnc':             'hgnc',
                'hgnc symbol':      'hgnc.symbol',
                'pubchem compound':  'pubchem.compound',
                'kegg compound':    'kegg.compound',
                'kegg reaction':    'kegg.reaction',
                'kegg pathway':     'kegg.pathway',
                'reactome':         'reactome',
                'wikipathways':     'wikipathways',
                'pato':             'pato',
                'mirbase':          'mirbase',
                'pubmed':           'pubmed',
            }
            urn_db = db_map.get(db, db.replace(' ', '.'))
            miriam = f'urn:miriam:{urn_db}:{eid.replace(":", "%3A")}'
        data_nodes.append({
            'gid': gid, 'label': label, 'cd_cls': cd_cls,
            'cx': cx, 'cy': cy, 'w': w, 'h': h, 'miriam': miriam,
        })

    if not data_nodes:
        raise RuntimeError("No DataNode elements found in GPML file.")

    # ── Parse Biopax section for PublicationXrefs (PubMed references) ─────────
    # GPML embeds a Biopax block at the end with PublicationXref entries.
    # Interaction elements reference them via <BiopaxRef> child elements.
    NS_BP  = "http://www.biopax.org/release/biopax-level3.owl#"
    NS_OWL = "http://www.w3.org/2002/07/owl#"

    biopax_pubmed = {}   # rdf:id → "urn:miriam:pubmed:PMID"
    bp_block = root.find(f'{pfx}Biopax')
    if bp_block is None:
        bp_block = root.find('Biopax')
    if bp_block is not None:
        for pxref in bp_block.iter():
            # Works for both namespaced and plain PublicationXref tags
            if not pxref.tag.endswith('PublicationXref'):
                continue
            rdf_id = (pxref.get(f'{{{NS_RDF}}}id') or
                      pxref.get('rdf:id') or
                      pxref.get('id', ''))
            pmid   = ''
            db_str = ''
            for child in pxref:
                tag = child.tag.split('}')[-1].lower()
                if tag == 'id':
                    pmid = (child.text or '').strip()
                elif tag == 'db':
                    db_str = (child.text or '').strip().lower()
            if pmid and 'pubmed' in db_str:
                biopax_pubmed[rdf_id] = f'urn:miriam:pubmed:{pmid}'

    # ── Build per-Interaction MIRIAM URN list ─────────────────────────────────
    # Combines: (a) direct <Xref> on the Interaction, (b) BiopaxRef → PubMed
    _IA_DB_MAP = {
        'reactome':         'reactome',
        'wikipathways':     'wikipathways',
        'kegg pathway':     'kegg.pathway',
        'kegg reaction':    'kegg.reaction',
        'kegg compound':    'kegg.compound',
        'rhea':             'rhea',
        'cas':              'cas',
        'ec-code':          'ec-code',
        'uniprot':          'uniprot',
        'uniprot-trembl':   'uniprot',
        'uniprot/trembl':   'uniprot',
        'pubmed':           'pubmed',
        'chebi':            'obo.chebi',
        'pato':             'pato',
        'ncbigene':         'ncbigene',
        'entrez gene':      'ncbigene',
        'ensembl':          'ensembl',
        'hmdb':             'hmdb',
        'pubchem compound': 'pubchem.compound',
        'hgnc':             'hgnc',
        'hgnc symbol':      'hgnc.symbol',
    }

    def _ia_miriam_list(ia_elem):
        """Return list of MIRIAM URN strings for a GPML Interaction element."""
        urns = []
        # (a) Direct <Xref> child
        xref = ia_elem.find(f'{pfx}Xref')
        if xref is None:
            xref = ia_elem.find('Xref')
        if xref is not None:
            db  = (xref.get('Database', '') or '').strip().lower()
            eid = (xref.get('ID', '')       or '').strip()
            if db and eid and db != 'unknown':
                urn_db = _IA_DB_MAP.get(db, db.replace(' ', '.'))
                urns.append(f'urn:miriam:{urn_db}:{eid.replace(":", "%3A")}')
        # (b) BiopaxRef → PubMed via Biopax section
        for bpref in ia_elem.findall(f'{pfx}BiopaxRef'):
            ref_id = (bpref.text or '').strip()
            urn = biopax_pubmed.get(ref_id)
            if urn:
                urns.append(urn)
        for bpref in ia_elem.findall('BiopaxRef'):
            ref_id = (bpref.text or '').strip()
            urn = biopax_pubmed.get(ref_id)
            if urn and urn not in urns:
                urns.append(urn)
        return urns

    # ── Collect interactions using MIM-aware resolution ───────────────────────
    interactions_raw = list(root.iter(f'{pfx}Interaction'))
    dn_ids    = {dn['gid'] for dn in data_nodes}
    label_els = list(root.iter(f'{pfx}Label'))
    label_ids = {lb.get('GraphId') for lb in label_els}

    # Map: anchor_id -> parent interaction element
    anchor_to_parent = {}
    for ia in interactions_raw:
        gr = ia.find(f'{pfx}Graphics')
        if gr is not None:
            for a in gr.findall(f'{pfx}Anchor'):
                aid = a.get('GraphId')
                if aid:
                    anchor_to_parent[aid] = ia

    # Map: anchor_id -> DataNodes connecting IN (substrate/modifier) or OUT (product)
    from collections import defaultdict
    anchor_dn_in  = defaultdict(list)   # (dn_gid, arrowhead)
    anchor_dn_out = defaultdict(list)
    anchor_to_spoke_ia = defaultdict(list)  # anchor_id -> spoke Interaction elements

    INHIBIT_ARROWS  = {'tbar', 'mim-inhibition', 'inhibition', 't'}
    CATALYSIS_ARROWS = {'mim-catalysis', 'catalysis', 'mim-stimulation',
                        'mimstimulation', 'arrow', ''}

    for ia in interactions_raw:
        gr = ia.find(f'{pfx}Graphics')
        if gr is None: continue
        pts = gr.findall(f'{pfx}Point')
        if len(pts) < 2: continue
        src   = pts[0].get('GraphRef', '')
        tgt   = pts[-1].get('GraphRef', '')
        arrow = (pts[-1].get('ArrowHead', '') or '').lower()
        if src in dn_ids and tgt in anchor_to_parent:
            anchor_dn_in[tgt].append((src, arrow))
            anchor_to_spoke_ia[tgt].append(ia)
        elif src in anchor_to_parent and tgt in dn_ids:
            anchor_dn_out[src].append((tgt, arrow))
            anchor_to_spoke_ia[src].append(ia)

    # Build reactions from label self-loops (MIM notation)
    # Merge multiple self-loops on the same label into one reaction.
    # MIRIAM is collected from the SPOKE interactions (DataNode→anchor), not the
    # self-loop hub, because in WP GPML the Xref lives on the spoke, not the hub.
    from collections import OrderedDict
    mim_reactions = OrderedDict()  # label_id -> {substrates, products, enzymes}
    for ia in interactions_raw:
        gr = ia.find(f'{pfx}Graphics')
        if gr is None: continue
        pts = gr.findall(f'{pfx}Point')
        if len(pts) < 2: continue
        src = pts[0].get('GraphRef', '')
        tgt = pts[-1].get('GraphRef', '')
        # Self-loop on a label = reaction hub
        if src in label_ids and tgt in label_ids and src == tgt:
            rxn = mim_reactions.setdefault(src,
                {'substrates': [], 'products': [], 'enzymes': [],
                 'ia_id': ia.get('GraphId', f'rxn_{src}'),
                 'miriam': [],   # filled below from spokes
                 'arrow': ''})
            anchors = [a.get('GraphId') for a in gr.findall(f'{pfx}Anchor')
                       if a.get('GraphId')]
            for anchor in anchors:
                for dn_id, arrow in anchor_dn_in.get(anchor, []):
                    if arrow in INHIBIT_ARROWS:
                        rxn['enzymes'].append((dn_id, 'INHIBITION'))
                    else:
                        rxn['substrates'].append(dn_id)
                for dn_id, arrow in anchor_dn_out.get(anchor, []):
                    rxn['products'].append(dn_id)
                # Collect MIRIAM from all spoke interactions into this reaction
                for spoke_ia in anchor_to_spoke_ia.get(anchor, []):
                    for urn in _ia_miriam_list(spoke_ia):
                        if urn not in rxn['miriam']:
                            rxn['miriam'].append(urn)

    # Build simple DataNode→DataNode interactions (non-MIM pathways)
    simple_interactions = []
    for ia in interactions_raw:
        gr = ia.find(f'{pfx}Graphics')
        if gr is None: continue
        pts = gr.findall(f'{pfx}Point')
        if len(pts) < 2: continue
        src   = pts[0].get('GraphRef', '')
        tgt   = pts[-1].get('GraphRef', '')
        arrow = (pts[-1].get('ArrowHead', '') or '').lower()
        if src in dn_ids and tgt in dn_ids:
            simple_interactions.append({
                'id': ia.get('GraphId', f'ia_{len(simple_interactions)}'),
                'src': src, 'tgt': tgt, 'arrow': arrow,
                'miriam': _ia_miriam_list(ia),
            })

    # Combine: use MIM reactions if found, else fall back to simple
    use_mim = bool(mim_reactions)
    total_rxns = (sum(1 for r in mim_reactions.values()
                      if r['substrates'] and r['products'])
                  if use_mim else len(simple_interactions))
    print(f"    GPML: {len(data_nodes)} nodes, "
          f"{total_rxns} reactions "
          f"({'MIM label-hub' if use_mim else 'direct'} mode)")

    # ── Build SBML/CellDesigner XML ───────────────────────────────────────────
    cd     = lambda name: etree.QName(NS_CD, name)
    nsmap  = {None: NS_SBML, 'celldesigner': NS_CD}

    sbml_root = etree.Element(etree.QName(NS_SBML, 'sbml'), nsmap=nsmap)
    sbml_root.set('level', '2')
    sbml_root.set('version', '4')

    model_el = etree.SubElement(sbml_root, etree.QName(NS_SBML, 'model'))
    model_el.set('id',   re.sub(r'[^A-Za-z0-9_]', '_', pathway_name))
    model_el.set('name', pathway_name)
    model_el.set('metaid', 'meta_model')

    canvas_w = max(board_w + 200, 800)
    canvas_h = max(board_h + 200, 600)

    # Model annotation inserted FIRST
    ann_el = etree.Element('annotation')
    model_el.insert(0, ann_el)
    ext = etree.SubElement(ann_el, cd('extension'))
    etree.SubElement(ext, cd('modelVersion')).text = '4.0'
    etree.SubElement(ext, cd('modelDisplay'),
                     sizeX=str(int(canvas_w)), sizeY=str(int(canvas_h)))
    etree.SubElement(ext, cd('listOfIncludedSpecies'))

    comp_alias_list = etree.SubElement(ext, cd('listOfCompartmentAliases'))
    ca = etree.SubElement(comp_alias_list, cd('compartmentAlias'),
                          id='ca1', compartment='default')
    etree.SubElement(ca, cd('class')).text = 'SQUARE'
    etree.SubElement(ca, cd('bounds'),
                     x='10', y='10',
                     w=str(int(canvas_w - 20)), h=str(int(canvas_h - 20)))
    etree.SubElement(ca, cd('namePoint'),
                     x=str(int(canvas_w / 2)), y=str(int(canvas_h - 15)))
    etree.SubElement(ca, cd('doubleLine'),
                     thickness='12.0', outerWidth='2.0', innerWidth='1.0')
    etree.SubElement(ca, cd('paint'), color='FFCCCC00', scheme='Color')

    # Deferred lists — appended in correct order at end
    csa_list  = etree.Element(cd('listOfComplexSpeciesAliases'))
    sa_list   = etree.Element(cd('listOfSpeciesAliases'))
    prot_list = etree.Element(cd('listOfProteins'))
    gene_list = etree.Element(cd('listOfGenes'))
    rna_list  = etree.Element(cd('listOfRNAs'))

    # Compartment
    comp_list_el = etree.SubElement(model_el, etree.QName(NS_SBML, 'listOfCompartments'))
    comp_el = etree.SubElement(comp_list_el, etree.QName(NS_SBML, 'compartment'))
    comp_el.set('id', 'default'); comp_el.set('name', 'default')
    comp_el.set('size', '1');     comp_el.set('units', 'volume')
    comp_el.set('metaid', 'meta_default')

    # Species
    sp_list_el  = etree.SubElement(model_el, etree.QName(NS_SBML, 'listOfSpecies'))
    gid_to_sid  = {}
    alias_of    = {}
    ref_counters = {'PROTEIN': 0, 'GENE': 0, 'RNA': 0}

    for i, dn in enumerate(data_nodes):
        sid   = f's{i+1}'
        label = dn['label'] or f'species_{i+1}'
        cls   = dn['cd_cls']
        gid_to_sid[dn['gid']] = sid

        sp_el = etree.SubElement(sp_list_el, etree.QName(NS_SBML, 'species'))
        sp_el.set('id', sid); sp_el.set('metaid', sid)
        sp_el.set('name', label); sp_el.set('compartment', 'default')
        sp_el.set('initialAmount', '0')

        sp_ann = etree.SubElement(sp_el, etree.QName(NS_SBML, 'annotation'))
        sp_ext   = etree.SubElement(sp_ann, cd('extension'))
        identity = etree.SubElement(sp_ext, cd('speciesIdentity'))
        etree.SubElement(identity, cd('class')).text = cls
        etree.SubElement(identity, cd('name')).text  = label
        etree.SubElement(sp_ext, cd('positionToCompartment')).text = 'inside'

        if cls == 'PROTEIN':
            rid = f'p_{ref_counters["PROTEIN"]}'; ref_counters['PROTEIN'] += 1
            etree.SubElement(identity, cd('proteinReference')).text = rid
            etree.SubElement(prot_list, cd('protein'), id=rid, name=label, type='GENERIC')
        elif cls == 'GENE':
            rid = f'g_{ref_counters["GENE"]}'; ref_counters['GENE'] += 1
            etree.SubElement(identity, cd('geneReference')).text = rid
            etree.SubElement(gene_list, cd('gene'), id=rid, name=label, type='GENE')
        elif cls == 'RNA':
            rid = f'r_{ref_counters["RNA"]}'; ref_counters['RNA'] += 1
            etree.SubElement(identity, cd('rnaReference')).text = rid
            etree.SubElement(rna_list, cd('RNA'), id=rid, name=label, type='RNA')

        if dn['miriam']:
            NS_DC = "http://purl.org/dc/elements/1.1/"
            NS_DCTERMS = "http://purl.org/dc/terms/"
            NS_VCARD   = "http://www.w3.org/2001/vcard-rdf/3.0#"
            NS_BQMODEL = "http://biomodels.net/model-qualifiers/"
            rdf_nsmap = {
                'rdf':     NS_RDF,
                'dc':      NS_DC,
                'dcterms': NS_DCTERMS,
                'vCard':   NS_VCARD,
                'bqbiol':  NS_BQ,
                'bqmodel': NS_BQMODEL,
            }
            rdf_el = etree.SubElement(sp_ann, f'{{{NS_RDF}}}RDF', nsmap=rdf_nsmap)
            desc   = etree.SubElement(rdf_el, f'{{{NS_RDF}}}Description',
                                      {f'{{{NS_RDF}}}about': f'#{sid}'})
            is_el  = etree.SubElement(desc, f'{{{NS_BQ}}}is')
            bag    = etree.SubElement(is_el, f'{{{NS_RDF}}}Bag')
            etree.SubElement(bag, f'{{{NS_RDF}}}li',
                             {f'{{{NS_RDF}}}resource': dn['miriam']})

        ax = dn['cx'] - dn['w'] / 2
        ay = dn['cy'] - dn['h'] / 2
        aw = max(dn['w'], 60.0)
        ah = max(dn['h'], 22.0)
        color = CD_COLOUR.get(cls, 'FFCCFF66')

        if cls == 'COMPLEX':
            aid = f'csa{i+1}'; alias_of[sid] = aid
            sa_elem = etree.SubElement(csa_list, cd('complexSpeciesAlias'),
                                       id=aid, species=sid, compartmentAlias='ca1')
        else:
            aid = f'sa{i+1}'; alias_of[sid] = aid
            sa_elem = etree.SubElement(sa_list, cd('speciesAlias'),
                                       id=aid, species=sid, compartmentAlias='ca1')

        etree.SubElement(sa_elem, cd('activity')).text = 'inactive'
        etree.SubElement(sa_elem, cd('bounds'),
                         x=str(round(ax,1)), y=str(round(ay,1)),
                         w=str(round(aw,1)), h=str(round(ah,1)))
        etree.SubElement(sa_elem, cd('font'), size='12')
        etree.SubElement(sa_elem, cd('view'), state='usual')
        if cls == 'COMPLEX':
            etree.SubElement(sa_elem, cd('backupSize'), w='0.0', h='0.0')
            etree.SubElement(sa_elem, cd('backupView'), state='none')
        uv = etree.SubElement(sa_elem, cd('usualView'))
        etree.SubElement(uv, cd('innerPosition'), x='0', y='0')
        etree.SubElement(uv, cd('boxSize'), width=str(round(aw,1)), height=str(round(ah,1)))
        etree.SubElement(uv, cd('singleLine'), width='1.0')
        etree.SubElement(uv, cd('paint'), color=color, scheme='Color')
        bv = etree.SubElement(sa_elem, cd('briefView'))
        etree.SubElement(bv, cd('innerPosition'), x='0', y='0')
        etree.SubElement(bv, cd('boxSize'), width=str(round(aw,1)), height=str(round(ah,1)))
        etree.SubElement(bv, cd('singleLine'), width='1.0')
        etree.SubElement(bv, cd('paint'), color=color, scheme='Color')
        etree.SubElement(sa_elem, cd('info'), state='empty',
                         angle='-1.5707963267948966')

    # Append extension lists in correct CellDesigner order
    ext.append(csa_list)
    ext.append(sa_list)
    ext.append(prot_list)
    ext.append(gene_list)
    ext.append(rna_list)
    etree.SubElement(ext, cd('listOfAntisenseRNAs'))
    etree.SubElement(ext, cd('listOfLayers'))

    # Reactions
    rxn_list_el = etree.SubElement(model_el, etree.QName(NS_SBML, 'listOfReactions'))

    # ── Map GPML arrow type → CellDesigner reactionType ─────────────────────
    _ARROW_TO_RXNTYPE = {
        'mim-conversion':     'STATE_TRANSITION',
        'mim-next-feature':   'STATE_TRANSITION',
        'mim-transcription':  'TRANSCRIPTIONAL_ACTIVATION',
        'mim-translation':    'TRANSLATIONAL_ACTIVATION',
        'mim-catalysis':      'STATE_TRANSITION',
        'mim-stimulation':    'KNOWN_TRANSITION_OMITTED',
        'mimstimulation':     'KNOWN_TRANSITION_OMITTED',
        'mim-inhibition':     'INHIBITION',
        'mim-cleavage':       'STATE_TRANSITION',
        'mim-covalent-bond':  'STATE_TRANSITION',
        'mim-binding':        'STATE_TRANSITION',
        'arrow':              'STATE_TRANSITION',
        'tbar':               'INHIBITION',
        '':                   'STATE_TRANSITION',
    }

    def _write_reaction(rxn_id, src_sid, tgt_sid,
                        enzymes=None, reversible=False,
                        rxn_type='STATE_TRANSITION', midpoints=None,
                        miriam_urns=None):
        """
        Write one CellDesigner reaction arrow from src_sid to tgt_sid.
        midpoints: list of (x,y) canvas coords for bend points (hub positions).
                   Converted to relative editPoints for CellDesigner.
        enzymes:   list of (sid, mod_type) for catalysts / inhibitors.
        """
        safe_id = re.sub(r'[^A-Za-z0-9_]', '_', rxn_id)
        # metaid must equal the id so rdf:about="#metaid" resolves correctly
        rxn_el  = etree.SubElement(rxn_list_el, etree.QName(NS_SBML, 'reaction'),
                                   id=safe_id,
                                   metaid=safe_id,
                                   reversible='true' if reversible else 'false')

        # ── Reaction annotation (FIRST child, before listOfReactants/Products) ──
        # Minerva structure: <annotation> contains cd:extension then rdf:RDF,
        # followed by listOfReactants and listOfProducts as siblings of annotation.
        # annotation must be in SBML namespace (not bare 'annotation').
        rxn_ann = etree.SubElement(rxn_el, etree.QName(NS_SBML, 'annotation'))
        rxn_ext = etree.SubElement(rxn_ann, cd('extension'))
        etree.SubElement(rxn_ext, cd('reactionType')).text = rxn_type

        src_alias = alias_of.get(src_sid, '')
        tgt_alias = alias_of.get(tgt_sid, '')

        br  = etree.SubElement(rxn_ext, cd('baseReactants'))
        brs = etree.SubElement(br, cd('baseReactant'),
                               species=src_sid, alias=src_alias)
        etree.SubElement(brs, cd('linkAnchor'), position='E')

        bpp = etree.SubElement(rxn_ext, cd('baseProducts'))
        bps = etree.SubElement(bpp, cd('baseProduct'),
                               species=tgt_sid, alias=tgt_alias)
        etree.SubElement(bps, cd('linkAnchor'), position='W')

        etree.SubElement(rxn_ext, cd('listOfReactantLinks'))
        etree.SubElement(rxn_ext, cd('listOfProductLinks'))

        n_pts  = len(midpoints) if midpoints else 0
        policy = 'direct' if n_pts == 0 else 'square'
        conn   = etree.SubElement(rxn_ext, cd('connectScheme'),
                                  connectPolicy=policy,
                                  rectangleIndex=str(n_pts))
        ld = etree.SubElement(conn, cd('listOfLineDirection'))
        for k in range(n_pts + 1):
            etree.SubElement(ld, cd('lineDirection'), index=str(k), value='unknown')

        # editPoints: hub positions as relative coords within src→tgt bounding box
        if midpoints:
            src_dn = next((d for d in data_nodes
                           if gid_to_sid.get(d['gid']) == src_sid), None)
            tgt_dn = next((d for d in data_nodes
                           if gid_to_sid.get(d['gid']) == tgt_sid), None)
            if src_dn and tgt_dn:
                x0 = min(src_dn['cx'], tgt_dn['cx'])
                x1 = max(src_dn['cx'], tgt_dn['cx'])
                y0 = min(src_dn['cy'], tgt_dn['cy'])
                y1 = max(src_dn['cy'], tgt_dn['cy'])
                dx = (x1 - x0) or 1.0
                dy = (y1 - y0) or 1.0
                pts_str = ' '.join(
                    f'{(mx - x0) / dx:.4f},{(my - y0) / dy:.4f}'
                    for mx, my in midpoints)
                etree.SubElement(rxn_ext, cd('editPoints')).text = pts_str

        mod_list = etree.SubElement(rxn_ext, cd('listOfModification'))
        for enz_sid, mod_type in (enzymes or []):
            etree.SubElement(mod_list, cd('modification'),
                             type=mod_type,
                             modifiers=enz_sid,
                             alias=alias_of.get(enz_sid, ''),
                             targetLineIndex='-1,3')

        etree.SubElement(rxn_ext, cd('line'), width='1.0',
                         color='ff000000', type='Straight')

        # MIRIAM annotations — placed inside rxn_ann after cd:extension,
        # matching Minerva's exact structure:
        #   bqbiol:is (not isDescribedBy), rdf:about="#<metaid>" (= "#<id>"),
        #   nsmap registers rdf/bqbiol prefixes explicitly via lxml nsmap=.
        if miriam_urns:
            NS_DC = "http://purl.org/dc/elements/1.1/"
            NS_DCTERMS = "http://purl.org/dc/terms/"
            NS_VCARD   = "http://www.w3.org/2001/vcard-rdf/3.0#"
            NS_BQMODEL = "http://biomodels.net/model-qualifiers/"
            rdf_nsmap = {
                'rdf':     NS_RDF,
                'dc':      NS_DC,
                'dcterms': NS_DCTERMS,
                'vCard':   NS_VCARD,
                'bqbiol':  NS_BQ,
                'bqmodel': NS_BQMODEL,
            }
            rdf_el = etree.SubElement(rxn_ann, f'{{{NS_RDF}}}RDF', nsmap=rdf_nsmap)
            desc   = etree.SubElement(rdf_el, f'{{{NS_RDF}}}Description',
                                      {f'{{{NS_RDF}}}about': f'#{safe_id}'})
            is_el  = etree.SubElement(desc, f'{{{NS_BQ}}}is')
            bag    = etree.SubElement(is_el, f'{{{NS_RDF}}}Bag')
            for urn in miriam_urns:
                etree.SubElement(bag, f'{{{NS_RDF}}}li',
                                 {f'{{{NS_RDF}}}resource': urn})

        # ── listOfReactants / listOfProducts (AFTER annotation, per Minerva) ──
        r_el = etree.SubElement(rxn_el, etree.QName(NS_SBML, 'listOfReactants'))
        sr   = etree.SubElement(r_el, etree.QName(NS_SBML, 'speciesReference'),
                                species=src_sid)
        sr_ann = etree.SubElement(sr, etree.QName(NS_SBML, 'annotation'))
        etree.SubElement(etree.SubElement(sr_ann, cd('extension')),
                         cd('alias')).text = alias_of.get(src_sid, '')

        p_el = etree.SubElement(rxn_el, etree.QName(NS_SBML, 'listOfProducts'))
        pr   = etree.SubElement(p_el, etree.QName(NS_SBML, 'speciesReference'),
                                species=tgt_sid)
        pr_ann = etree.SubElement(pr, etree.QName(NS_SBML, 'annotation'))
        etree.SubElement(etree.SubElement(pr_ann, cd('extension')),
                         cd('alias')).text = alias_of.get(tgt_sid, '')

    # ── Helper: canvas centre of a GraphId element ────────────────────────────
    def _centre(gid):
        el = all_ids.get(gid)
        if el is None:
            return None, None
        gr = el.find(f'{pfx}Graphics')
        if gr is None:
            return None, None
        return float(gr.get('CenterX', 0)), float(gr.get('CenterY', 0))

    # ── Write reactions ───────────────────────────────────────────────────────
    rxn_count = 0

    if use_mim:
        for label_id, rxn in mim_reactions.items():
            subs  = rxn['substrates']
            prods = rxn['products']
            if not subs or not prods:
                continue

            arrow_type = rxn.get('arrow', '').lower()
            rxn_type   = _ARROW_TO_RXNTYPE.get(arrow_type, 'STATE_TRANSITION')
            reversible  = rxn.get('reversible', False)

            # Hub midpoint from the GPML Label element centre
            hub_x, hub_y = _centre(label_id)
            midpoints = [(hub_x, hub_y)] if hub_x is not None else None

            # Enzymes/inhibitors
            enzymes = []
            for enz_gid, mod_type in rxn.get('enzymes', []):
                enz_sid = gid_to_sid.get(enz_gid)
                if enz_sid:
                    enzymes.append((enz_sid, mod_type))

            # One reaction per (substrate, product) pair — all share the hub midpoint
            for s_idx, src_gid in enumerate(subs):
                src_sid = gid_to_sid.get(src_gid)
                if not src_sid:
                    continue
                for p_idx, tgt_gid in enumerate(prods):
                    tgt_sid = gid_to_sid.get(tgt_gid)
                    if not tgt_sid:
                        continue
                    r_id = (rxn['ia_id']
                            if s_idx == 0 and p_idx == 0
                            else f"{rxn['ia_id']}_s{s_idx}_p{p_idx}")
                    _write_reaction(r_id, src_sid, tgt_sid,
                                    enzymes=enzymes,
                                    reversible=reversible,
                                    rxn_type=rxn_type,
                                    midpoints=midpoints,
                                    miriam_urns=rxn.get('miriam', []))
                    rxn_count += 1
    else:
        for j, ia in enumerate(simple_interactions):
            src_sid = gid_to_sid.get(ia['src'])
            tgt_sid = gid_to_sid.get(ia['tgt'])
            if not src_sid or not tgt_sid:
                continue
            arrow    = ia.get('arrow', '').lower()
            rxn_type = _ARROW_TO_RXNTYPE.get(arrow, 'STATE_TRANSITION')
            _write_reaction(ia['id'] or f'rxn_{j+1}',
                            src_sid, tgt_sid, rxn_type=rxn_type,
                            miriam_urns=ia.get('miriam', []))
            rxn_count += 1

    etree.ElementTree(sbml_root).write(
        str(output_path), xml_declaration=True, encoding='UTF-8', pretty_print=True
    )
    print(f"    GPML → CellDesigner ✓  "
          f"({len(data_nodes)} species, {rxn_count} reactions written)")

# ── Unified converter ─────────────────────────────────────────────────────────
CONVERTERS = {
    ".sbgn": sbgn_to_celldesigner,
    ".sbgnml": sbgn_to_celldesigner,
    ".sbml": sbml_to_celldesigner,
    ".xml": sbml_to_celldesigner,
    #".gpml": gpml_to_celldesigner,
    ".gpml": gpml_to_celldesigner,
}

def convert_to_celldesigner(input_file: str) -> Path:
    input_path = Path(input_file).resolve()
    output_path = OUTPUT_DIR / (input_path.stem + "_celldesigner.xml")
    ext = input_path.suffix.lower()
    if not input_path.exists():
        raise FileNotFoundError(f"Input file not found: {input_path}")
    if ext not in CONVERTERS:
        raise ValueError(
            f"Unsupported format '{ext}'. Supported: {', '.join(CONVERTERS)}"
        )
    print(f"\n[Converting] {input_path.name}")
    CONVERTERS[ext](input_path, output_path)
    print(f"  ✓ Saved → {output_path.name}")
    return output_path


def batch_convert(folder: str):
    folder_path = Path(folder)
    files = sorted(
        f for f in folder_path.iterdir() if f.suffix.lower() in CONVERTERS
    )
    if not files:
        print(f"No supported files found in {folder_path}")
        return

    print(f"\n[Batch] Found {len(files)} file(s).")
    success, failed = 0, []
    for f in files:
        try:
            convert_to_celldesigner(str(f))
            success += 1
        except NotImplementedError as e:
            print(f"  ⚠ Skipped: {f.name} — {str(e).splitlines()[0]}")
            failed.append(f.name)
        except Exception as e:
            print(f"  ✗ Failed: {f.name}\n    {e}")
            failed.append(f.name)

    print(f"\n[Done] {success} succeeded, {len(failed)} skipped/failed.")
    if failed:
        print(f"  Not converted: {', '.join(failed)}")


# ── CLI ───────────────────────────────────────────────────────────────────────
if __name__ == "__main__":
    check_setup()
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(0)
    arg = sys.argv[1]
    if arg == "--batch":
        batch_convert(sys.argv[2] if len(sys.argv) == 3 else "input")
    else:
        try:
            convert_to_celldesigner(arg)
        except (FileNotFoundError, ValueError, RuntimeError, NotImplementedError) as e:
            print(f"[ERROR] {e}")
            sys.exit(1)