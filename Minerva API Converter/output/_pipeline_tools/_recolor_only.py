import argparse
from pathlib import Path
from lxml import etree

NS_CD = "http://www.sbml.org/2001/ns/celldesigner"

# OLD working colors:
OLD_BLUE = "ff99ccff"    # boxes/complexes that were blue
OLD_PURPLE = "ffcc99ff"  # boxes/complexes that were purple

# NEW requested colors:
NEW_GRAY = "ffd9d9d9"    # blue -> gray
NEW_BLUE = "ff99ccff"    # purple -> blue


def recolor_only(input_xml: Path, output_xml: Path):
    parser = etree.XMLParser(remove_blank_text=False, recover=False)
    tree = etree.parse(str(input_xml), parser)
    root = tree.getroot()

    changed_blue_to_gray = 0
    changed_purple_to_blue = 0

    # IMPORTANT:
    # This only changes existing paint color attributes.
    # It does not create/remove/resize any boxes.
    for paint in root.xpath('.//*[local-name()="paint" and namespace-uri()=$ns]', ns=NS_CD):
        color = (paint.get("color") or "").lower()

        if color == OLD_BLUE:
            paint.set("color", NEW_GRAY)
            changed_blue_to_gray += 1

        elif color == OLD_PURPLE:
            paint.set("color", NEW_BLUE)
            changed_purple_to_blue += 1

    tree.write(str(output_xml), xml_declaration=True, encoding="UTF-8", pretty_print=False)

    # Validate XML syntax
    etree.parse(str(output_xml), etree.XMLParser(recover=False))

    print(f"Saved: {output_xml}")
    print(f"Blue -> gray changes: {changed_blue_to_gray}")
    print(f"Purple -> blue changes: {changed_purple_to_blue}")
    print("No boxes/layout/aliases were changed.")


def main():
    parser = argparse.ArgumentParser(description="Color-only patch for CellDesigner XML. No box/layout/alias changes.")
    parser.add_argument("input_xml", help="Already-working CellDesigner XML file")
    parser.add_argument("--output", default=None, help="Output XML path")
    args = parser.parse_args()

    input_xml = Path(args.input_xml)

    if args.output:
        output_xml = Path(args.output)
    else:
        output_xml = input_xml.with_name(input_xml.stem + "_recolor_only.xml")

    recolor_only(input_xml, output_xml)


if __name__ == "__main__":
    main()
