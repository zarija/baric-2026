"""Shared Matplotlib styles and reproducible PDF output for the article."""

from io import BytesIO

import matplotlib.pyplot as plt
from pypdf import PdfReader, PdfWriter, Transformation

from study_inputs import FIGURES


def axes_style(ink, size, edge, width=0.55):
    return {
        "pdf.fonttype": 42,
        "font.family": "DejaVu Sans",
        "font.size": size,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": width,
        "axes.edgecolor": edge,
        "axes.labelcolor": ink,
        "text.color": ink,
        "xtick.color": ink,
        "ytick.color": ink,
    }


INK, BLUE, TEAL, AMBER = "#182532", "#225882", "#00716b", "#9B500D"
SLATE = "#435d70"
WIDTH, LEFT, RIGHT = 6.4, 0.098, 0.973
PAPER_STYLE = {
    **axes_style(INK, 7.6, "#56626c", width=0.6),
    "axes.labelsize": 8,
    "axes.labelpad": 2,
    "axes.spines.left": True,
    "axes.axisbelow": True,
    "xtick.major.size": 2.4,
    "ytick.major.size": 2.4,
    "xtick.major.width": 0.55,
    "ytick.major.width": 0.55,
    "xtick.major.pad": 2,
    "ytick.major.pad": 2,
    "lines.solid_capstyle": "round",
    "legend.frameon": False,
}


def save(fig, name, *, creator=None):
    """Omit timestamps and preserve each figure's original PDF credit."""
    metadata = {"CreationDate": None}
    if creator is not None:
        metadata.update(Creator=creator, ModDate=None)
    fig.savefig(FIGURES / (name + ".pdf"), metadata=metadata)
    plt.close(fig)


def vector(fig):
    """Keep a Matplotlib panel in memory as one vector PDF page."""
    buf = BytesIO()
    fig.savefig(buf, format="pdf", metadata={"CreationDate": None})
    plt.close(fig)
    return PdfReader(buf).pages[0]


def stack(name, pages, gap=6):
    """Keep each panel's aspect ratio and put the plots on a single PDF page."""
    width = max(float(p.mediabox.width) for p in pages)
    scales = [width / float(p.mediabox.width) for p in pages]
    heights = [s * float(p.mediabox.height) for s, p in zip(scales, pages)]
    y = sum(heights) + gap * (len(pages) - 1)
    writer = PdfWriter()
    out = writer.add_blank_page(width, y)
    for p, s, h in zip(pages, scales, heights):
        y -= h
        out.merge_transformed_page(p, Transformation().scale(s).translate(0, y))
        y -= gap
    out.compress_content_streams()
    writer.write(FIGURES / (name + ".pdf"))
