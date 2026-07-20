# Converter

Converter is a biological pathway conversion project for converting pathway files such as **SBML/XML, GPML, and SBGN/SBGN-ML** into **CellDesigner-compatible XML**.

The goal is to make pathway files openable, readable, and easier to analyze in **CellDesigner**.

---

## Project Purpose

Biological pathway files from sources such as Reactome may contain pathway structure, species, reactions, complexes, and annotations. However, these files are not always directly suitable for visualization in CellDesigner.

NeidiConverter provides conversion pipelines to:

- Convert pathway files into CellDesigner-compatible XML
- Preserve existing pathway layout where possible
- Improve complex visualization
- Add color coding for readability
- Support Docker-based execution for easier setup and sharing

---

## Conversion Methods

This project contains two conversion methods:

```text
1. MINERVA API Converter
2. Local Python Converter
```

---

# Method 1: MINERVA API Converter

## Overview

The MINERVA API method sends the input pathway file to the online MINERVA conversion API. MINERVA performs the format-specific conversion and returns a CellDesigner SBML/XML file.

After MINERVA returns the XML, Python post-processing is applied to improve the visualization.

## Pipeline

```text
Input SBML / GPML / SBGN
        ↓
Python sends file to MINERVA API
        ↓
MINERVA converts the file
        ↓
CellDesigner SBML/XML is returned
        ↓
Python post-processing is applied
        ↓
Final CellDesigner XML is saved
```

## What Post-processing Does

After MINERVA generates the base CellDesigner XML, the Python script reads and improves that XML.

Post-processing includes:

- Color coding pathway elements
- Identifying complexes and protein members
- Showing 1–4 protein members inside complexes
- Keeping large or unclear complexes compact
- Cleaning problematic metadata
- Preserving source layout when layout information exists

## MINERVA API Folder Structure

```text
Minerva API Converter/
│
├── Dockerfile
├── requirements.txt
├── README.md
├── minerva_conv.py
│
├── input/
│   └── pathway_file.sbml
│
└── output/
```

## MINERVA Requirements

```text
requests
lxml
```

## Run MINERVA Method Without Docker

```bash
python minerva_conv.py --batch input --output output
```

## Run MINERVA Method With Docker

### Step 1: Open terminal in the MINERVA folder

```powershell
cd "E:\NeidiConverter\Minerva API Converter"
```

### Step 2: Build Docker image

```powershell
docker build -t neidiconverter-minerva .
```

### Step 3: Place input files

Place SBML, GPML, or SBGN files inside:

```text
input/
```

### Step 4: Run container

#### Windows PowerShell

```powershell
docker run --rm `
  -v "${PWD}\input:/app/input" `
  -v "${PWD}\output:/app/output" `
  neidiconverter-minerva
```

#### Windows Command Prompt

```cmd
docker run --rm -v "%cd%\input:/app/input" -v "%cd%\output:/app/output" neidiconverter-minerva
```

### Step 5: Check output

Converted files will be generated in:

```text
output/
```

---

# Method 2: Local Python Converter

## Overview

The Local Python Converter runs the conversion logic locally inside Python. It does not depend on the MINERVA API for conversion.

This method may use:

- Python conversion logic
- `python-libsbml`
- XML parsing
- Java runtime
- JAR files for conversion support
- Gradio interface for user interaction

## Pipeline

```text
Input SBML / GPML / SBGN
        ↓
Local Python converter runs
        ↓
Python parses input file locally
        ↓
Java/JAR tools are used if required
        ↓
CellDesigner XML is generated
        ↓
Final output is saved
```

## Local Python Converter Folder Structure

```text
Local Python Converter/
│
├── Dockerfile
├── requirements.txt
├── README.md
├── converter.py
├── app.py
│
├── jars/
│   └── required .jar files
│
├── input/
│   └── pathway_file.sbml
│
└── output/
```

## Local Python Requirements

```text
requests
lxml
python-libsbml
gradio
```

Additional dependencies may be required depending on imports used inside `converter.py` or `app.py`.

## Why Java Is Required

The local Python converter may call JAR files for conversion tasks such as SBGN/SBGN-ML processing. Therefore, the Docker image includes a Java runtime.

## Run Local Python Converter With Docker

### Step 1: Open terminal in the local converter folder

```powershell
cd "E:\NeidiConverter\Local Python Converter"
```

### Step 2: Build Docker image

```powershell
docker build -t neidiconverter-local .
```

### Step 3A: Run Gradio app

#### Windows PowerShell

```powershell
docker run --rm -p 7860:7860 `
  -v "${PWD}\input:/app/input" `
  -v "${PWD}\output:/app/output" `
  neidiconverter-local
```

#### Windows Command Prompt

```cmd
docker run --rm -p 7860:7860 -v "%cd%\input:/app/input" -v "%cd%\output:/app/output" neidiconverter-local
```

Open in browser:

```text
http://localhost:7860
```

### Step 3B: Run converter.py directly

#### Windows PowerShell

```powershell
docker run --rm `
  -v "${PWD}\input:/app/input" `
  -v "${PWD}\output:/app/output" `
  neidiconverter-local python converter.py --batch input
```

#### Windows Command Prompt

```cmd
docker run --rm -v "%cd%\input:/app/input" -v "%cd%\output:/app/output" neidiconverter-local python converter.py --batch input
```

### Step 4: Check output

Converted files will be generated in:

```text
output/
```

---

# Docker Explanation

Docker is used to package the converter code and required dependencies into a reproducible environment.

Without Docker, users may need to manually install:

- Python
- Python packages
- Java
- JAR dependencies
- System-specific libraries
- Environment paths

With Docker, the user only needs Docker Desktop installed. The converter runs inside the Docker container, while local `input` and `output` folders are mounted into the container.

## Docker File Mounting

```text
Local input folder   → Docker /app/input
Docker /app/output   → Local output folder
```

The conversion happens inside Docker, but input and output files remain accessible on the user's machine.

---

# Color Legend

The visualization uses color coding to improve readability.

| Color / Shape | Meaning |
|---|---|
| Blue box | Expanded complex with visible protein members |
| Green small rectangle | Individual protein/component inside a complex |
| Purple box | Compact complex where proteins are not displayed |
| Green oval/circle | Simple molecule, ion, or small chemical compound |

Examples of green oval/circle molecules include:

```text
ATP, ADP, H2O, Pi, Ca2+, cAMP, DAG, IP3
```

---

# Complex Visualization Logic

The script handles protein complexes using a rule-based visualization approach.

```text
1–4 proteins      → show protein boxes inside the complex
More than 4       → keep compact to avoid overcrowding
No safe members   → keep compact
```

This avoids making large complexes unreadable.

---

# Current Limitations

## 1. Missing SBML Layout Information

Some SBML files do not contain proper layout information. If the source file has no layout data, the converter cannot fully preserve or reconstruct the pathway layout.

Result:

```text
crowded layout
overlapping molecules
incorrect visual arrangement
```

This is mainly a source-file limitation.

## 2. Orthogonal Layout Issue

CellDesigner may fail when applying Orthogonal layout after inner protein boxes have been added.

Possible error:

```text
LayoutException: -1
ArrayIndexOutOfBoundsException: -1
```

Recommended rule:

```text
Do not apply Orthogonal layout after adding inner protein boxes.
```

## 3. Global Scaling Is Unsafe

Using layout scaling greater than `1.0` can break CellDesigner because it may affect reaction points and geometry metadata.

Recommended setting:

```text
--scale 1.0
```

## 4. Canvas Expansion Is Unsafe

Changing the CellDesigner white canvas/background size directly in XML can cause errors in some files.

## 5. Large Complexes Are Not Fully Expanded

Complexes with more than 4 proteins are kept compact because showing all proteins inside the complex can make the diagram unreadable.

## 6. MINERVA API Requires Internet

The MINERVA method depends on:

- Internet connection
- MINERVA API availability
- MINERVA output quality

---

# Recommended Usage

## Use MINERVA API Method When

- Fast baseline conversion is needed
- Internet is available
- MINERVA supports the input format
- Source file has usable layout information

## Use Local Python Converter When

- External API dependency should be avoided
- More control over conversion logic is needed
- Local parsing and JAR-based conversion are required

---

# Docker Status

```text
MINERVA API Docker      → lightweight image with Python, requests, lxml
Local Python Docker     → full image with Python packages, Java runtime, and JAR support
```

The two Docker setups are kept separate to avoid dependency conflicts and keep each method easier to manage.

---

# Quick Commands

## MINERVA API Method

```powershell
cd "E:\NeidiConverter\Minerva API Converter"
docker build -t neidiconverter-minerva .
docker run --rm `
  -v "${PWD}\input:/app/input" `
  -v "${PWD}\output:/app/output" `
  neidiconverter-minerva
```

## Local Python Method

```powershell
cd "E:\NeidiConverter\Local Python Converter"
docker build -t neidiconverter-local .
docker run --rm -p 7860:7860 `
  -v "${PWD}\input:/app/input" `
  -v "${PWD}\output:/app/output" `
  neidiconverter-local
```

---

# Summary

NeidiConverter provides two Docker-supported conversion pipelines for generating CellDesigner-compatible XML from biological pathway files.

The MINERVA API method provides a fast API-based conversion route with Python post-processing. The local Python method provides a fully local conversion route with Python, Java, and JAR-based support.

Docker makes both methods easier to run, share, and reproduce across different systems.
