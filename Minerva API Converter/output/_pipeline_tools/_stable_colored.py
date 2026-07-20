import argparse
import re
import time
from collections import defaultdict
from pathlib import Path

import requests
from lxml import etree

BASE_URL = "https://minerva-service.lcsb.uni.lu/minerva/api/convert"
INPUT_FOLDER = "input"
OUTPUT_FOLDER = "output"

PATCH_VERSION = "stable-clean-color-v1-no-alias-conversion"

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

COLOR_COMPLEX_WITH_MEMBER_INFO = "ff99ccff"   # blue
COLOR_COMPLEX_NO_MEMBER_INFO = "ffcc99ff"     # purple
COLOR_COMPLEX_LIKE_SKIPPED = "ffffcc99"       # orange


def detect_format(file_path: Path):
    return FORMAT_MAP.get(file_path.suffix.lower())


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


def read_source_members(source_path: Path):
    by_id = defaultdict(list)
    by_name = {}
    uri_to_name = {}

    try:
        root = etree.parse(str(source_path), etree.XMLParser(recover=True)).getroot()
    except Exception:
        return by_id, by_name

    species = root.xpath('.//*[local-name()="species"]')

    for sp in species:
        sid = sp.get("id")
        sname = clean_name(sp.get("name") or sid or "")
        if not sname or looks_complex(sname):
            continue
        for li in sp.xpath('.//*[local-name()="li"]'):
            res = li.get(f"{{{NS_RDF}}}resource")
            if res:
                leaf = uri_leaf(res)
                if leaf:
                    uri_to_name.setdefault(leaf, sname)

    for sp in species:
        sid = sp.get("id")
        sname = clean_name(sp.get("name") or sid or "")
        if not sid:
            continue

        raw = []
        for li in sp.xpath('.//*[local-name()="hasPart"]//*[local-name()="li"]'):
            res = li.get(f"{{{NS_RDF}}}resource")
            if res:
                leaf = uri_leaf(res)
                raw.append(uri_to_name.get(leaf, leaf))

        if not raw and looks_complex(sname):
            for li in sp.xpath('.//*[local-name()="li"]'):
                res = li.get(f"{{{NS_RDF}}}resource")
                if res and "uniprot" in res.lower():
                    leaf = uri_leaf(res)
                    raw.append(uri_to_name.get(leaf, leaf))

        if not raw and ":" in sname and not sname.lower().endswith("2+"):
            raw.extend(p.strip() for p in sname.split(":") if p.strip())

        seen = set()
        for item in raw:
            item = clean_name(item)
            if item and item not in seen:
                seen.add(item)
                by_id[sid].append(item)

        if by_id[sid] and sname:
            by_name[sname.lower()] = by_id[sid]

    return by_id, by_name


def output_species_names(model):
    out = {}
    if model is None:
        return out
    for sp in model.xpath('.//*[local-name()="species"]'):
        sid = sp.get("id")
        if sid:
            out[sid] = clean_name(sp.get("name") or sid).lower()
    return out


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


def set_alias_color(alias, color: str):
    changed = 0
    for view_name in ("usualView", "briefView"):
        view = alias.find(f"{{{NS_CD}}}{view_name}")
        if view is None:
            continue
        paint = view.find(f"{{{NS_CD}}}paint")
        if paint is not None:
            paint.set("color", color)
            paint.set("scheme", "Color")
            changed += 1
    return changed


def color_existing_complexes(root, source_path: Path):
    model = first_model(root)
    ext = model_cd_extension(model)
    if ext is None:
        return {"complex_with_members": 0, "complex_no_members": 0, "complex_like_skipped": 0}

    by_id, by_name = read_source_members(source_path)
    names = output_species_names(model)

    list_csa = ext.find(f"{{{NS_CD}}}listOfComplexSpeciesAliases")
    list_sa = ext.find(f"{{{NS_CD}}}listOfSpeciesAliases")

    stats = {"complex_with_members": 0, "complex_no_members": 0, "complex_like_skipped": 0}

    if list_csa is not None:
        for csa in list_csa.findall(f"{{{NS_CD}}}complexSpeciesAlias"):
            sid = csa.get("species", "")
            has_members = bool(by_id.get(sid) or by_name.get(names.get(sid, "")))
            if has_members:
                set_alias_color(csa, COLOR_COMPLEX_WITH_MEMBER_INFO)
                stats["complex_with_members"] += 1
            else:
                set_alias_color(csa, COLOR_COMPLEX_NO_MEMBER_INFO)
                stats["complex_no_members"] += 1

    if list_sa is not None:
        for sa in list_sa.findall(f"{{{NS_CD}}}speciesAlias"):
            sid = sa.get("species", "")
            sp_name = names.get(sid, "")
            if looks_complex(sp_name) or by_id.get(sid) or by_name.get(sp_name):
                set_alias_color(sa, COLOR_COMPLEX_LIKE_SKIPPED)
                stats["complex_like_skipped"] += 1

    return stats


def patch_file_safely(output_path: Path, source_path: Path):
    parser = etree.XMLParser(remove_blank_text=False, recover=False)
    tree = etree.parse(str(output_path), parser)
    root = tree.getroot()

    removed_creator = remove_model_level_dc_creator(root)
    stats = color_existing_complexes(root, source_path)

    tmp = output_path.with_suffix(".tmp.xml")
    tree.write(str(tmp), xml_declaration=True, encoding="UTF-8", pretty_print=False)

    etree.parse(str(tmp), etree.XMLParser(recover=False))
    tmp.replace(output_path)

    print(
        "  Safe patch applied: "
        f"removed dc:creator={removed_creator}; "
        f"blue={stats['complex_with_members']}; "
        f"purple={stats['complex_no_members']}; "
        f"orange={stats['complex_like_skipped']}"
    )


def convert_file(file_path: Path, output_folder: Path):
    input_format = detect_format(file_path)
    if input_format is None:
        print(f"Skipping unsupported file: {file_path.name}")
        return

    url = f"{BASE_URL}/{input_format}:CellDesigner_SBML"
    size_kb = file_path.stat().st_size / 1024

    print(f"\nProcessing: {file_path.name}")
    print(f"URL: {url}")
    print(f"Size: {size_kb:.2f} KB")

    try:
        with open(file_path, "rb") as f:
            print("Sending request...")
            response = requests.post(
                url,
                data=f,
                headers={"Content-Type": "application/octet-stream"},
                timeout=(30, 300),
            )

        print("Response received")
        print("Status:", response.status_code)

        if response.status_code != 200:
            print("Server response:")
            print(response.text[:1000])
            return

        raw_path = output_folder / f"{file_path.stem}_raw_minerva.xml"
        patched_path = output_folder / f"{file_path.stem}_colored_safe.xml"

        raw_path.write_bytes(response.content)
        patched_path.write_bytes(response.content)

        print(f"Saved raw MINERVA backup: {raw_path}")
        print(f"Saved safe colored output: {patched_path}")

        patch_file_safely(patched_path, file_path)

    except Exception as e:
        print("Exception:")
        print(repr(e))


def main():
    print(f"MINERVA patch version: {PATCH_VERSION}")

    parser = argparse.ArgumentParser(
        description="Reactome SBML to CellDesigner XML via MINERVA, with safe dc:creator cleanup and complex color coding."
    )
    parser.add_argument("--batch", nargs="?", const=INPUT_FOLDER, default=INPUT_FOLDER, help="Input folder")
    parser.add_argument("--output", default=OUTPUT_FOLDER, help="Output folder")
    args = parser.parse_args()

    input_folder = Path(args.batch)
    output_folder = Path(args.output)
    output_folder.mkdir(exist_ok=True)

    for file in input_folder.glob("*"):
        if file.is_file():
            convert_file(file, output_folder)
            time.sleep(3)

    print("\nFinished")


if __name__ == "__main__":
    main()
