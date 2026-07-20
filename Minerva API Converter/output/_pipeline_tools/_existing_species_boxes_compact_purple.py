import argparse
import math
import re
import time
from pathlib import Path

import requests
from lxml import etree

BASE_URL = "https://minerva-service.lcsb.uni.lu/minerva/api/convert"
INPUT_FOLDER = "input"
OUTPUT_FOLDER = "output"

PATCH_VERSION = "existing-species-inner-boxes-max4-purple-compact-v2"

FORMAT_MAP = {
    ".xml": "SBML",
    ".sbml": "SBML",
    ".gpml": "GPML",
    ".sbgn": "SBGN-ML",
    ".sbgnml": "SBGN-ML",
}

NS_CD = "http://www.sbml.org/2001/ns/celldesigner"
NS_RDF = "http://www.w3.org/1999/02/22-rdf-syntax-ns#"
NS_DC = "http://purl.org/dc/elements/1.1/"
NS_DCTERMS = "http://purl.org/dc/terms/"

DEFAULT_MAX_MEMBERS = 4
DEFAULT_SCALE = 1.0

COLOR_COMPLEX_WITH_BOXES = "ff99ccff"       # blue
COLOR_COMPLEX_TOO_MANY = "ffcc99ff"         # purple
COLOR_COMPLEX_LIKE_SKIPPED = "ffcc99ff"     # purple for ordinary skipped aliases
COLOR_MEMBER_PROTEIN = "FFCCFFCC"           # green


def detect_format(file_path: Path):
    return FORMAT_MAP.get(file_path.suffix.lower())


def cd(name: str):
    return etree.QName(NS_CD, name)


def lname(elem):
    return etree.QName(elem).localname if elem is not None and isinstance(elem.tag, str) else ""


def clean_name(text: str) -> str:
    text = str(text or "").replace("%3A", ":")
    text = re.sub(r"\s*\[[^\]]+\]\s*$", "", text).strip()
    return re.sub(r"\s+", " ", text)


def uri_leaf(uri: str) -> str:
    uri = (uri or "").strip().replace("%3A", ":")
    if not uri:
        return ""
    if uri.startswith("urn:miriam:"):
        return uri.split(":")[-1]
    if "identifiers.org/" in uri:
        tail = uri.rstrip("/").rsplit("/", 1)[-1]
        return tail.split(":")[-1]
    return uri.rstrip("/").rsplit("/", 1)[-1].split(":")[-1]


def looks_complex(name: str) -> bool:
    low = (name or "").lower()
    return (
        ":" in (name or "")
        or "complex" in low
        or "oligomer" in low
        or "dimer" in low
        or "trimer" in low
        or "tetramer" in low
        or "heptamer" in low
        or "hexamer" in low
    )


def first_model(root):
    found = root.xpath('.//*[local-name()="model"]')
    return found[0] if found else None


def model_cd_extension(model):
    if model is None:
        return None
    found = model.xpath(
        './*[local-name()="annotation"]/*[local-name()="extension" and namespace-uri()=$ns]',
        ns=NS_CD,
    )
    return found[0] if found else None


def species_class(species):
    return species.xpath('string(.//*[local-name()="speciesIdentity"]/*[local-name()="class"])')


def output_species_names(model):
    out = {}
    for sp in model.xpath('./*[local-name()="listOfSpecies"]/*[local-name()="species"]'):
        sid = sp.get("id")
        if sid:
            out[sid] = clean_name(sp.get("name") or sid).lower()
    return out


def current_ids(root):
    ids = set()
    for e in root.iter():
        if isinstance(e.tag, str) and e.get("id"):
            ids.add(e.get("id"))
    return ids


def next_id(used: set, prefix: str):
    i = 1
    while f"{prefix}{i}" in used:
        i += 1
    val = f"{prefix}{i}"
    used.add(val)
    return val


def get_bounds(alias):
    b = alias.find(f"{{{NS_CD}}}bounds")
    if b is None:
        return None
    try:
        return float(b.get("x", 0)), float(b.get("y", 0)), float(b.get("w", 0)), float(b.get("h", 0)), b
    except Exception:
        return None


def set_box_size(alias, w, h, x=None, y=None):
    got = get_bounds(alias)
    if got:
        _, _, _, _, b = got
        if x is not None:
            b.set("x", f"{x:.1f}")
        if y is not None:
            b.set("y", f"{y:.1f}")
        b.set("w", f"{w:.1f}")
        b.set("h", f"{h:.1f}")

    for view_name in ("usualView", "briefView"):
        view = alias.find(f"{{{NS_CD}}}{view_name}")
        if view is not None:
            box = view.find(f"{{{NS_CD}}}boxSize")
            if box is not None:
                box.set("width", f"{w:.1f}")
                box.set("height", f"{h:.1f}")


def make_compact_purple_box(alias, label_text=""):
    """For complexes where we are NOT showing proteins inside:
    keep a single compact purple box instead of a large empty parent box.
    """
    set_alias_color(alias, COLOR_COMPLEX_TOO_MANY)

    got = get_bounds(alias)
    if not got:
        return False

    x, y, w, h, _ = got
    label_len = len(clean_name(label_text or ""))

    # Compact, but large enough for most labels.
    new_w = max(80.0, min(150.0, label_len * 5.5 + 24.0))
    new_h = max(26.0, min(45.0, h))

    # If original box is already small, do not enlarge unnecessarily.
    new_w = min(max(new_w, 70.0), max(w, 150.0))
    new_h = min(max(new_h, 24.0), max(h, 45.0))

    # Keep center stable.
    cx = x + w / 2.0
    cy = y + h / 2.0
    new_x = cx - new_w / 2.0
    new_y = cy - new_h / 2.0

    set_box_size(alias, new_w, new_h, x=new_x, y=new_y)
    return True


def set_alias_color(alias, color: str):
    for view_name in ("usualView", "briefView"):
        view = alias.find(f"{{{NS_CD}}}{view_name}")
        if view is None:
            continue
        paint = view.find(f"{{{NS_CD}}}paint")
        if paint is not None:
            paint.set("color", color)
            paint.set("scheme", "Color")


def remove_model_level_dc_creator(root):
    model = first_model(root)
    if model is None:
        return 0

    removed = 0
    for ann in model.xpath('./*[local-name()="annotation"]'):
        creators = ann.xpath(
            './/*[local-name()="creator" and (namespace-uri()=$dc or namespace-uri()=$dct)]',
            dc=NS_DC,
            dct=NS_DCTERMS,
        )
        for creator in creators:
            parent = creator.getparent()
            if parent is not None:
                parent.remove(creator)
                removed += 1
    return removed


def scale_geometry(root, scale: float):
    if abs(scale - 1.0) < 1e-9:
        return

    attrs = {
        "modelDisplay": ("sizeX", "sizeY"),
        "bounds": ("x", "y", "w", "h"),
        "namePoint": ("x", "y"),
        "boxSize": ("width", "height"),
        "editPoint": ("x", "y"),
        "point": ("x", "y"),
    }

    for e in root.iter():
        if not isinstance(e.tag, str):
            continue
        for attr in attrs.get(lname(e), ()):
            val = e.get(attr)
            if val is None:
                continue
            try:
                e.set(attr, f"{float(val) * scale:.1f}")
            except ValueError:
                pass


def build_existing_member_map(model):
    """Map RDF leaf ids such as UniProt Q9HC29 to existing CellDesigner species.

    This is the key difference from the broken scripts:
    we do NOT create fake species in listOfIncludedSpecies.
    We reuse existing real protein species already present in the MINERVA output.
    """
    leaf_to_member = {}

    for sp in model.xpath('./*[local-name()="listOfSpecies"]/*[local-name()="species"]'):
        sid = sp.get("id")
        name = clean_name(sp.get("name") or sid)
        cls = species_class(sp)

        if not sid or cls == "COMPLEX":
            continue

        for li in sp.xpath('.//*[local-name()="li"]'):
            res = li.get(f"{{{NS_RDF}}}resource")
            if not res:
                continue

            leaf = uri_leaf(res)
            if leaf:
                leaf_to_member.setdefault(
                    leaf,
                    {
                        "species_id": sid,
                        "name": name,
                        "class": cls,
                    },
                )

    return leaf_to_member


def get_complex_protein_members(complex_species, leaf_to_member):
    members = []
    seen_species_ids = set()

    for li in complex_species.xpath('.//*[local-name()="hasPart"]//*[local-name()="li"]'):
        res = li.get(f"{{{NS_RDF}}}resource")
        if not res:
            continue

        leaf = uri_leaf(res)
        member = leaf_to_member.get(leaf)

        # User asked specifically for proteins inside complexes.
        if not member or member.get("class") != "PROTEIN":
            continue

        sid = member["species_id"]
        if sid in seen_species_ids:
            continue

        seen_species_ids.add(sid)
        members.append(member)

    return sorted(members, key=lambda m: m.get("name", "").lower())


def remove_old_inner_aliases(list_sa):
    removed = 0
    for old in list(list_sa.findall(f"{{{NS_CD}}}speciesAlias")):
        if (old.get("id") or "").startswith("innerbox_"):
            list_sa.remove(old)
            removed += 1
    return removed


def layout_members(parent_x, parent_y, parent_w, parent_h, count):
    """Spacious 1-4 member layout inside parent complex."""
    box_w = 70.0
    box_h = 24.0
    gap_x = 10.0
    gap_y = 10.0
    top = 42.0

    if count == 1:
        needed_w = max(parent_w, 120.0)
        needed_h = max(parent_h, 92.0)
    elif count == 2:
        needed_w = max(parent_w, 170.0)
        needed_h = max(parent_h, 92.0)
    elif count == 3:
        needed_w = max(parent_w, 180.0)
        needed_h = max(parent_h, 126.0)
    else:
        needed_w = max(parent_w, 180.0)
        needed_h = max(parent_h, 132.0)

    # Add small whitespace around inner boxes
    needed_w += 10.0
    needed_h += 12.0

    # Parent is shifted later, so positions are calculated from final top-left.
    positions = []

    if count == 1:
        rels = [(needed_w / 2.0 - box_w / 2.0, top)]
    elif count == 2:
        start_x = needed_w / 2.0 - (2 * box_w + gap_x) / 2.0
        rels = [(start_x, top), (start_x + box_w + gap_x, top)]
    elif count == 3:
        rels = [
            (needed_w / 2.0 - box_w / 2.0, top),
            (needed_w / 2.0 - gap_x / 2.0 - box_w, top + box_h + gap_y),
            (needed_w / 2.0 + gap_x / 2.0, top + box_h + gap_y),
        ]
    else:
        start_x = needed_w / 2.0 - (2 * box_w + gap_x) / 2.0
        rels = []
        for r in range(2):
            for c in range(2):
                rels.append((start_x + c * (box_w + gap_x), top + r * (box_h + gap_y)))

    for rel_x, rel_y in rels:
        positions.append(
            (
                parent_x + rel_x,
                parent_y + rel_y,
                box_w,
                box_h,
                rel_x,
                rel_y,
            )
        )

    return positions, needed_w, needed_h


def add_inner_alias(list_sa, alias_id, member, parent_alias_id, compartment_alias, x, y, w, h, rel_x, rel_y):
    """Add a nested alias that references an EXISTING real protein species."""
    attrs = {
        "id": alias_id,
        "species": member["species_id"],
        "complexSpeciesAlias": parent_alias_id,
    }
    if compartment_alias:
        attrs["compartmentAlias"] = compartment_alias

    sa = etree.SubElement(list_sa, cd("speciesAlias"), **attrs)

    etree.SubElement(sa, cd("activity")).text = "inactive"
    etree.SubElement(sa, cd("bounds"), x=f"{x:.1f}", y=f"{y:.1f}", w=f"{w:.1f}", h=f"{h:.1f}")
    etree.SubElement(sa, cd("font"), size="10")
    etree.SubElement(sa, cd("view"), state="usual")

    usual = etree.SubElement(sa, cd("usualView"))
    etree.SubElement(usual, cd("innerPosition"), x=f"{rel_x:.1f}", y=f"{rel_y:.1f}")
    etree.SubElement(usual, cd("boxSize"), width=f"{w:.1f}", height=f"{h:.1f}")
    etree.SubElement(usual, cd("singleLine"), width="1.0")
    etree.SubElement(usual, cd("paint"), color=COLOR_MEMBER_PROTEIN, scheme="Color")

    brief = etree.SubElement(sa, cd("briefView"))
    etree.SubElement(brief, cd("innerPosition"), x="0.0", y="0.0")
    etree.SubElement(brief, cd("boxSize"), width=f"{w:.1f}", height=f"{h:.1f}")
    etree.SubElement(brief, cd("singleLine"), width="1.0")
    etree.SubElement(brief, cd("paint"), color=COLOR_MEMBER_PROTEIN, scheme="Color")

    etree.SubElement(sa, cd("info"), state="empty", angle="-1.5707963267948966")


def patch_existing_species_boxes(xml_path: Path, output_path: Path, max_members: int = DEFAULT_MAX_MEMBERS, scale: float = DEFAULT_SCALE):
    parser = etree.XMLParser(remove_blank_text=False, recover=False)
    tree = etree.parse(str(xml_path), parser)
    root = tree.getroot()

    model = first_model(root)
    ext = model_cd_extension(model)
    if model is None or ext is None:
        raise RuntimeError("No CellDesigner model/extension found.")

    remove_model_level_dc_creator(root)

    scale_geometry(root, scale)

    list_sa = ext.find(f"{{{NS_CD}}}listOfSpeciesAliases")
    list_csa = ext.find(f"{{{NS_CD}}}listOfComplexSpeciesAliases")

    if list_sa is None or list_csa is None:
        raise RuntimeError("Missing listOfSpeciesAliases or listOfComplexSpeciesAliases.")

    removed_old = remove_old_inner_aliases(list_sa)
    used = current_ids(root)

    species_by_id = {
        sp.get("id"): sp
        for sp in model.xpath('./*[local-name()="listOfSpecies"]/*[local-name()="species"]')
        if sp.get("id")
    }
    names = output_species_names(model)
    leaf_to_member = build_existing_member_map(model)
    species_by_id = {
        sp.get("id"): sp
        for sp in model.xpath('./*[local-name()="listOfSpecies"]/*[local-name()="species"]')
        if sp.get("id")
    }

    added = 0
    blue = 0
    purple = 0
    orange = 0
    skipped_unmapped = 0

    # Complex-like normal speciesAlias: do not expand. Keep one compact purple box.
    for sa in list_sa.findall(f"{{{NS_CD}}}speciesAlias"):
        if (sa.get("id") or "").startswith("innerbox_"):
            continue
        sid = sa.get("species", "")
        if looks_complex(names.get(sid, "")):
            sp = species_by_id.get(sid)
            label = sp.get("name") if sp is not None else sid
            make_compact_purple_box(sa, label)
            orange += 1

    # Only existing complexSpeciesAlias parents are expanded.
    for csa in list_csa.findall(f"{{{NS_CD}}}complexSpeciesAlias"):
        parent_sid = csa.get("species", "")
        parent_alias_id = csa.get("id", "")
        parent_species = species_by_id.get(parent_sid)

        if parent_species is None or not parent_alias_id:
            continue

        members = get_complex_protein_members(parent_species, leaf_to_member)

        if not members:
            # No proteins to display: keep one compact purple complex box.
            label = parent_species.get("name") if parent_species is not None else parent_sid
            make_compact_purple_box(csa, label)
            purple += 1
            continue

        if len(members) > max_members:
            # Too many proteins to show: keep one compact purple complex box.
            label = parent_species.get("name") if parent_species is not None else parent_sid
            make_compact_purple_box(csa, label)
            purple += 1
            continue

        bounds = get_bounds(csa)
        if not bounds:
            skipped_unmapped += 1
            continue

        set_alias_color(csa, COLOR_COMPLEX_WITH_BOXES)

        x, y, w, h, _ = bounds
        _, needed_w, needed_h = layout_members(x, y, w, h, len(members))

        # Keep parent centre stable after resize.
        cx0 = x + w / 2.0
        cy0 = y + h / 2.0
        new_x = cx0 - needed_w / 2.0
        new_y = cy0 - needed_h / 2.0

        positions, needed_w, needed_h = layout_members(new_x, new_y, needed_w, needed_h, len(members))
        set_box_size(csa, needed_w, needed_h, x=new_x, y=new_y)

        for member, pos in zip(members, positions):
            alias_id = next_id(used, "innerbox_")
            mx, my, mw, mh, rel_x, rel_y = pos
            add_inner_alias(
                list_sa,
                alias_id=alias_id,
                member=member,
                parent_alias_id=parent_alias_id,
                compartment_alias=csa.get("compartmentAlias"),
                x=mx,
                y=my,
                w=mw,
                h=mh,
                rel_x=rel_x,
                rel_y=rel_y,
            )
            added += 1

        blue += 1

    tree.write(str(output_path), xml_declaration=True, encoding="UTF-8", pretty_print=False)
    etree.parse(str(output_path), etree.XMLParser(recover=False))

    print(
        f"Patched: {output_path}\n"
        f"  added inner boxes={added}\n"
        f"  blue complexes with boxes={blue}\n"
        f"  purple >{max_members} protein complexes={purple}\n"
        f"  purple skipped ordinary aliases={orange}\n"
        f"  removed old inner boxes={removed_old}\n"
        f"  skipped={skipped_unmapped}"
    )


def convert_with_minerva(file_path: Path, output_folder: Path, max_members: int, scale: float):
    input_format = detect_format(file_path)
    if input_format is None:
        print(f"Skipping unsupported file: {file_path.name}")
        return

    url = f"{BASE_URL}/{input_format}:CellDesigner_SBML"
    print(f"\nProcessing: {file_path.name}")
    print(f"URL: {url}")
    print(f"Size: {file_path.stat().st_size / 1024:.2f} KB")

    with open(file_path, "rb") as f:
        print("Sending request...")
        response = requests.post(
            url,
            data=f,
            headers={"Content-Type": "application/octet-stream"},
            timeout=(30, 300),
        )

    print("Status:", response.status_code)
    if response.status_code != 200:
        print(response.text[:1000])
        return

    raw_path = output_folder / f"{file_path.stem}_raw_minerva.xml"
    patched_path = output_folder / f"{file_path.stem}_existing_species_boxes.xml"

    raw_path.write_bytes(response.content)
    patched_path.write_bytes(response.content)

    print(f"Saved raw MINERVA backup: {raw_path}")
    patch_existing_species_boxes(patched_path, patched_path, max_members=max_members, scale=scale)


def main():
    print(f"MINERVA patch version: {PATCH_VERSION}")

    parser = argparse.ArgumentParser(
        description="Create real inner protein boxes by reusing existing protein species aliases. Does not create fake includedSpecies and does not convert ordinary speciesAlias to complexSpeciesAlias."
    )

    parser.add_argument("--batch", nargs="?", const=INPUT_FOLDER, default=None, help="Folder of Reactome/SBML inputs to convert using MINERVA.")
    parser.add_argument("--patch-xml", default=None, help="Patch an already-created CellDesigner XML file directly.")
    parser.add_argument("--output", default=OUTPUT_FOLDER, help="Output folder.")
    parser.add_argument("--max-members", type=int, default=DEFAULT_MAX_MEMBERS, help="Max proteins to draw as boxes. Default: 4.")
    parser.add_argument("--scale", type=float, default=DEFAULT_SCALE, help="Scale layout. Default 1.0. Use 1.2 or 1.35 for more space.")

    args = parser.parse_args()

    output_folder = Path(args.output)
    output_folder.mkdir(exist_ok=True)

    if args.patch_xml:
        xml_path = Path(args.patch_xml)
        out_path = output_folder / f"{xml_path.stem}_existing_species_boxes.xml"
        patch_existing_species_boxes(xml_path, out_path, max_members=args.max_members, scale=args.scale)
        return

    input_folder = Path(args.batch or INPUT_FOLDER)

    for file in input_folder.glob("*"):
        if file.is_file():
            try:
                convert_with_minerva(file, output_folder, max_members=args.max_members, scale=args.scale)
            except Exception as e:
                print("Exception:", repr(e))
            time.sleep(3)

    print("\nFinished")


if __name__ == "__main__":
    main()
