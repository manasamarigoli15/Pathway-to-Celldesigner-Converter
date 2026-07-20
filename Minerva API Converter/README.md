# Converter — MINERVA API Method

This setup runs the **MINERVA API-based converter** for converting pathway files such as SBML/SBGN/GPML into **CellDesigner-compatible XML**.

The conversion is performed through the online MINERVA API. The local Python script sends input files to MINERVA, receives the converted CellDesigner XML, and saves the result in the output folder.

---

## Project Purpose

This Converter is used to convert biological pathway files into CellDesigner XML format so that they can be opened, visualized, and edited in CellDesigner.

This README is only for the **MINERVA API method**.

---

## Required Files

For the MINERVA API method, the project folder should contain:

```text
NeidiConverter/
│
├── minerva_conv.py
├── requirements.txt
├── Dockerfile
├── README.md
│
├── input/
│   └── your_file.sbml
│
└── output/
```
---

## Requirements

```bash
pip install -r requirements.txt
```

---

## Run Without Docker

From the project folder:

```bash
python minerva_conv.py --batch .\input\ --scale 1

```

---

## Dockerfile

Use this Dockerfile for the MINERVA API method:

```dockerfile
FROM python:3.11-slim

WORKDIR /app

COPY requirements.txt .

RUN pip install --no-cache-dir -r requirements.txt

COPY minerva_conv.py .

RUN mkdir -p input output

CMD ["python", "minerva_conv.py", "--batch", "input", "--output", "output"]
```

---

## Build Docker Image

Run this from the project folder where the Dockerfile is located:

```bash
docker build -t neidiconverter-minerva .
```

---

## Run Docker Container

### Windows PowerShell

```powershell
docker run --rm `
  -v ${PWD}\input:/app/input `
  -v ${PWD}\output:/app/output `
  neidiconverter-minerva
```

### macOS/Linux

```bash
docker run --rm \
  -v "$PWD/input:/app/input" \
  -v "$PWD/output:/app/output" \
  neidiconverter-minerva
```

---

## Input and Output

Place input pathway files inside:

```text
input/
```

After running the converter, output files will be written to:

```text
output/
```

---

## Supported Input Formats

The converter can support pathway files handled by the MINERVA API, such as:

```text
SBML / XML
GPML
SBGN / SBGN-ML
```

Support depends on the formats handled in `minerva_conv.py`.

---

## Important Notes

- Internet connection is required.
- The MINERVA API must be available.
- Conversion quality depends on the input file and the layout information available in the source file.
- Some SBML files may not contain proper layout information, which can cause crowded or incorrect layouts.
- Docker is used only for packaging and reproducibility. It does not change the conversion logic.

---

## Known Limitations

1. Some SBML files may not contain layout information.
2. Converted diagrams may have overlapping pathway elements if the original layout is missing or poor.
3. Orthogonal layout in CellDesigner may fail after post-processing.
4. MINERVA API method depends on an external online service.
5. Very large files may take longer to process.

---

## Summary

The MINERVA API Docker setup packages only the required Python environment and `minerva_conv.py`. It allows users to run the converter consistently on different systems by mounting local `input` and `output` folders into the Docker container.