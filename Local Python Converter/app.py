"""
Bio-Converter — Hugging Face Spaces Gradio frontend (v2)
"""

import shutil
import tempfile
from pathlib import Path

import gradio as gr

try:
    from converter import convert_to_celldesigner, check_setup, CONVERTERS
except ImportError as e:
    raise SystemExit(f"[ERROR] Could not import converter.py: {e}")

SUPPORTED_EXTENSIONS = list(CONVERTERS.keys())
SUPPORTED_LABEL      = ", ".join(f"*{e}" for e in SUPPORTED_EXTENSIONS)


def run_conversion(uploaded_files):
    if not uploaded_files:
        return [], "⚠  No files uploaded."

    # Gradio passes a single path string when one file is uploaded and a list
    # when multiple are uploaded — normalise to always a list.
    if isinstance(uploaded_files, (str, Path)):
        uploaded_files = [uploaded_files]

    import io, sys

    work_dir     = Path(tempfile.mkdtemp())
    output_paths = []
    log_lines    = []
    succeeded    = 0
    failed       = 0

    for uploaded_file in uploaded_files:
        src = Path(uploaded_file)
        ext = src.suffix.lower()
        log_lines.append(f"── {src.name} ──")

        if ext not in SUPPORTED_EXTENSIONS:
            log_lines.append(
                f"✗  Unsupported type '{ext}'. Supported: {SUPPORTED_LABEL}\n"
            )
            failed += 1
            continue

        input_copy = work_dir / src.name

        try:
            shutil.copy2(src, input_copy)

            buf = io.StringIO()
            old_stdout = sys.stdout
            sys.stdout = buf
            try:
                output_path = convert_to_celldesigner(str(input_copy))
            finally:
                sys.stdout = old_stdout

            log = buf.getvalue()
            log_lines.append(log)

            if output_path and output_path.exists():
                result_tmp = work_dir / output_path.name
                shutil.copy2(output_path, result_tmp)
                output_paths.append(str(result_tmp))
                log_lines.append(f"✓  Saved → {output_path.name}\n")
                succeeded += 1
            else:
                log_lines.append("✗  Conversion produced no output.\n")
                failed += 1

        except Exception as exc:
            log_lines.append(f"✗  Error: {exc}\n")
            failed += 1

    summary = f"Done — {succeeded} succeeded, {failed} failed."
    full_log = summary + "\n\n" + "\n".join(log_lines)
    return output_paths, full_log


# ── Custom CSS ─────────────────────────────────────────────────────────────────
CSS = """
@import url('https://fonts.googleapis.com/css2?family=DM+Mono:wght@300;400;500&family=Syne:wght@400;600;800&display=swap');

/* ── Reset & base ── */
*, *::before, *::after { box-sizing: border-box; }

body, .gradio-container, .main, footer {
    background: #050d14 !important;
    font-family: 'DM Mono', monospace !important;
}

/* hide gradio footer */
footer { display: none !important; }
.gradio-container { max-width: 860px !important; margin: 0 auto !important; padding: 0 24px 60px !important; }

/* ── Dot-grid background ── */
body::before {
    content: '';
    position: fixed; inset: 0; z-index: 0; pointer-events: none;
    background-image: radial-gradient(circle, #1a3a4a 1px, transparent 1px);
    background-size: 28px 28px;
    opacity: 0.35;
}

/* ── Header ── */
#hdr {
    position: relative; z-index: 1;
    padding: 52px 0 36px;
    text-align: center;
}
#hdr .eyebrow {
    font-family: 'DM Mono', monospace;
    font-size: 0.7rem;
    letter-spacing: 0.22em;
    color: #2dd4bf;
    text-transform: uppercase;
    margin-bottom: 14px;
}
#hdr h1 {
    font-family: 'Syne', sans-serif;
    font-size: 3rem;
    font-weight: 800;
    color: #e2f0f7;
    margin: 0 0 10px;
    line-height: 1;
    letter-spacing: -0.03em;
}
#hdr h1 span { color: #2dd4bf; }
#hdr .sub {
    color: #4a7a8a;
    font-size: 0.82rem;
    letter-spacing: 0.04em;
    margin: 0 0 22px;
}
/* format badges */
.fmt-badges { display: flex; justify-content: center; gap: 8px; flex-wrap: wrap; }
.fmt-badge {
    background: #0a1e28;
    border: 1px solid #1a4a5a;
    border-radius: 4px;
    color: #2dd4bf;
    font-family: 'DM Mono', monospace;
    font-size: 0.72rem;
    padding: 4px 10px;
    letter-spacing: 0.08em;
}
.arrow { color: #1a4a5a; font-size: 0.9rem; align-self: center; }

/* ── Cards ── */
.card {
    position: relative; z-index: 1;
    background: #070f18;
    border: 1px solid #0f2535;
    border-radius: 14px;
    padding: 28px;
    margin-bottom: 16px;
}
.card-title {
    font-family: 'DM Mono', monospace;
    font-size: 0.68rem;
    letter-spacing: 0.18em;
    color: #2dd4bf;
    text-transform: uppercase;
    margin-bottom: 16px;
    display: flex;
    align-items: center;
    gap: 8px;
}
.card-title::before {
    content: '';
    display: inline-block;
    width: 6px; height: 6px;
    border-radius: 50%;
    background: #2dd4bf;
    box-shadow: 0 0 8px #2dd4bf;
}

/* ── Upload zone ── */
.upload-zone .wrap {
    border: 1.5px dashed #1a4a5a !important;
    border-radius: 10px !important;
    background: #050d14 !important;
    min-height: 130px !important;
    transition: border-color 0.25s, background 0.25s !important;
}
.upload-zone .wrap:hover {
    border-color: #2dd4bf !important;
    background: #070f18 !important;
}
.upload-zone label span, .upload-zone .label-wrap span { color: #4a7a8a !important; font-size: 0.8rem !important; }

/* ── File count badge ── */
.file-count-badge {
    display: inline-block;
    background: #0a2a3a;
    border: 1px solid #1a4a5a;
    border-radius: 20px;
    color: #2dd4bf;
    font-family: 'DM Mono', monospace;
    font-size: 0.68rem;
    padding: 3px 10px;
    margin-left: 10px;
    letter-spacing: 0.06em;
    vertical-align: middle;
}

/* ── Convert button ── */
#cvt-btn {
    background: linear-gradient(135deg, #0d4a5a 0%, #0a7a6a 100%) !important;
    border: 1px solid #2dd4bf44 !important;
    border-radius: 8px !important;
    color: #e2f0f7 !important;
    font-family: 'DM Mono', monospace !important;
    font-size: 0.88rem !important;
    font-weight: 500 !important;
    letter-spacing: 0.12em !important;
    height: 50px !important;
    text-transform: uppercase !important;
    transition: all 0.2s !important;
    box-shadow: 0 0 20px #2dd4bf18 !important;
}
#cvt-btn:hover {
    background: linear-gradient(135deg, #0f5a6e 0%, #0c9a86 100%) !important;
    box-shadow: 0 0 30px #2dd4bf33 !important;
    transform: translateY(-1px) !important;
}

/* ── Download area ── */
#dl-area .wrap {
    background: #050d14 !important;
    border: 1.5px solid #1a4a5a !important;
    border-radius: 10px !important;
    min-height: 80px !important;
}
#dl-area a, #dl-area button {
    color: #2dd4bf !important;
    font-family: 'DM Mono', monospace !important;
}

/* ── Log box ── */
#log-box {
    border-radius: 10px !important;
    overflow: hidden !important;
}
#log-box textarea {
    font-family: 'DM Mono', monospace !important;
    font-size: 0.74rem !important;
    line-height: 1.7 !important;
    color: #4a9a7a !important;
    background: #030a10 !important;
    border: 1.5px solid #0f2535 !important;
    border-radius: 10px !important;
    padding: 14px !important;
}

/* ── Labels ── */
label > span, .label-wrap > span {
    font-family: 'DM Mono', monospace !important;
    font-size: 0.72rem !important;
    letter-spacing: 0.1em !important;
    color: #4a7a8a !important;
    text-transform: uppercase !important;
}

/* ── Accordion ── */
.accordion {
    background: #070f18 !important;
    border: 1px solid #0f2535 !important;
    border-radius: 14px !important;
}
.accordion > .label-wrap { padding: 16px 20px !important; }
.accordion > .label-wrap span {
    color: #4a7a8a !important;
    font-size: 0.75rem !important;
    letter-spacing: 0.12em !important;
}
.prose { color: #4a7a8a !important; font-size: 0.8rem !important; }
.prose table { border-collapse: collapse; width: 100%; }
.prose td, .prose th {
    border: 1px solid #0f2535;
    padding: 8px 12px;
    color: #4a9a8a;
    font-size: 0.75rem;
}
.prose th { color: #2dd4bf; background: #050d14; }

/* ── Status indicator ── */
#status-dot {
    display: inline-block;
    width: 8px; height: 8px;
    border-radius: 50%;
    background: #2dd4bf;
    box-shadow: 0 0 10px #2dd4bf;
    animation: pulse 2s ease-in-out infinite;
    margin-right: 8px;
    vertical-align: middle;
}
@keyframes pulse {
    0%, 100% { opacity: 1; box-shadow: 0 0 10px #2dd4bf; }
    50%       { opacity: 0.4; box-shadow: 0 0 4px #2dd4bf; }
}

/* ── Pipeline diagram row ── */
.pipeline {
    display: flex;
    align-items: center;
    justify-content: center;
    gap: 0;
    margin: 18px 0 4px;
    flex-wrap: wrap;
}
.pipe-step {
    background: #0a1e28;
    border: 1px solid #1a4a5a;
    border-radius: 6px;
    padding: 5px 13px;
    font-size: 0.7rem;
    color: #2dd4bf;
    letter-spacing: 0.06em;
    white-space: nowrap;
}
.pipe-arrow {
    color: #1a4a5a;
    font-size: 1rem;
    padding: 0 4px;
}
"""

# ── Build UI ───────────────────────────────────────────────────────────────────
with gr.Blocks(title="Bio-Converter", css=CSS) as demo:

    # Header
    gr.HTML("""
    <div id="hdr">
        <div class="eyebrow"><span id="status-dot"></span>Bioinformatics Pipeline</div>
        <h1>Bio<span>Converter</span></h1>
        <p class="sub">Convert pathway files to CellDesigner-compatible XML — 100% offline</p>
        <div class="fmt-badges">
            <span class="fmt-badge">SBML</span>
            <span class="arrow">›</span>
            <span class="fmt-badge">SBGN</span>
            <span class="arrow">›</span>
            <span class="fmt-badge">SBGN-ML</span>
            <span class="arrow">›</span>
            <span class="fmt-badge">GPML</span>
            <span class="arrow">⟶</span>
            <span class="fmt-badge" style="border-color:#2dd4bf88; color:#e2f0f7;">CellDesigner XML</span>
        </div>
    </div>
    """)

    # Upload + convert card
    with gr.Group(elem_classes="card"):
        gr.HTML('<div class="card-title">01 — Upload your files <span class="file-count-badge">multi-file supported</span></div>')
        upload = gr.File(
            label=f"Drop files here or click to browse  ·  {SUPPORTED_LABEL}  ·  select multiple files at once",
            file_types=SUPPORTED_EXTENSIONS,
            file_count="multiple",
            elem_classes="upload-zone",
        )

    # Convert button
    convert_btn = gr.Button(
        "⟳  Run Conversion",
        variant="primary",
        elem_id="cvt-btn",
    )

    # Output card
    with gr.Group(elem_classes="card"):
        gr.HTML('<div class="card-title">02 — Download results</div>')
        download = gr.File(
            label="Converted CellDesigner XML files",
            interactive=False,
            file_count="multiple",
            elem_id="dl-area",
        )
        log_box = gr.Textbox(
            label="Pipeline log",
            lines=10,
            interactive=False,
            elem_id="log-box",
            placeholder="// conversion output will appear here...",
        )

    # Pipeline accordion
    with gr.Accordion("↳  Conversion pipeline details", open=False):
        gr.Markdown("""
| Input format | Extension | Pipeline |
|---|---|---|
| SBML L2 / L3 | `.sbml` `.xml` | libsbml → L2V4 downgrade → post-process |
| SBGN / SBGN-ML | `.sbgn` `.sbgnml` | cd2sbgnml JAR → post-process |
| GPML (WikiPathways) | `.gpml` | libgpml-all.jar → SBGN → cd2sbgnml JAR → post-process |

Output is one `<filename>_celldesigner.xml` per input file, ready to open in [CellDesigner](http://www.celldesigner.org/).  
Files are processed in an isolated temp directory and never stored permanently.
        """, elem_classes="prose")

    # Wire up
    convert_btn.click(
        fn=run_conversion,
        inputs=[upload],
        outputs=[download, log_box],
    )


if __name__ == "__main__":
    check_setup()
    demo.launch()