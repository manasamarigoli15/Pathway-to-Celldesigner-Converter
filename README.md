# Converter

This Converter converts biological pathway files such as **SBML/XML, GPML, and SBGN/SBGN-ML** into **CellDesigner-compatible XML**.

The project supports two conversion methods:

1. **MINERVA API Converter**
2. **Local Python Converter**

---

## Project Purpose

The goal of this project is to make pathway files openable and readable in **CellDesigner**.

The converter also improves the generated XML by adding:

- Color coding
- Compact complex boxes
- Protein member boxes for small complexes
- Basic metadata cleanup

---

## Method 1: MINERVA API Converter

This method sends the input file to the online **MINERVA API**.

```text
Input pathway file
        ↓
MINERVA API
        ↓
CellDesigner XML
        ↓
Python post-processing
        ↓
Final output XML
```

### Requirements

```text
requests
lxml
```

### Docker Run

Open terminal inside the `Minerva API Converter` folder:

```powershell
docker build -t neidiconverter-minerva .

docker run --rm `
  -v "${PWD}\input:/app/input" `
  -v "${PWD}\output:/app/output" `
  neidiconverter-minerva
```

Output files will be saved in:

```text
output/
```

---

## Method 2: Local Python Converter

This method runs the conversion locally using Python and supporting tools.

It may use:

- `converter.py`
- `app.py`
- Python packages
- Java runtime
- JAR files

```text
Input pathway file
        ↓
Local Python converter
        ↓
CellDesigner XML
        ↓
Final output XML
```

### Requirements

```text
requests
lxml
python-libsbml
gradio
```

### Docker Run

Open terminal inside the `Local Python Converter` folder:

```powershell
docker build -t neidiconverter-local .

docker run --rm -p 7860:7860 `
  -v "${PWD}\input:/app/input" `
  -v "${PWD}\output:/app/output" `
  neidiconverter-local
```

Then open:

```text
http://localhost:7860
```

---

## Folder Structure

```text
NeidiConverter/
│
├── Minerva API Converter/
│   ├── minerva_conv.py
│   ├── Dockerfile
│   ├── requirements.txt
│   ├── input/
│   └── output/
│
└── Local Python Converter/
    ├── converter.py
    ├── app.py
    ├── jars/
    ├── Dockerfile
    ├── requirements.txt
    ├── input/
    └── output/
```

---

## Color Legend

| Color / Shape | Meaning |
|---|---|
| Blue box | Expanded complex with visible protein members |
| Green small box | Protein/component inside a complex |
| Purple box | Compact complex where proteins are not displayed |
| Green oval/circle | Small molecule or ion |

---

## Known Limitations

- Some SBML files do not contain layout information.
- Missing layout can cause overlapping pathway elements.
- Orthogonal layout in CellDesigner may fail after adding inner protein boxes.
- Complexes with more than 4 proteins are kept compact to avoid overcrowding.
- MINERVA API method requires internet access.

---

## Summary

NeidiConverter provides Docker-supported pipelines for converting biological pathway files into CellDesigner XML.

- **MINERVA API method**: faster and lightweight, but depends on internet and MINERVA service.
- **Local Python method**: runs locally with more dependencies, including Java/JAR support.
