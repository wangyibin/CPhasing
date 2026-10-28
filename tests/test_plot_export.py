from pathlib import Path
from contextlib import nullcontext

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pytest

from cphasing import plot


class Figure:
    def __init__(self):
        self.saved = []

    def get_facecolor(self):
        return (1, 1, 1, 1)

    def findobj(self, match):
        return []

    def savefig(self, path, **kwargs):
        self.saved.append(Path(path))
        Path(path).write_bytes(b"matplotlib")


def test_pdf_saved_before_png_and_reused(tmp_path, monkeypatch):
    figure = Figure()
    pdf, png = tmp_path / "plot.pdf", tmp_path / "plot.png"
    monkeypatch.setattr(plot, "_load_png_backend", lambda: object())
    calls = []

    def convert(source, target, dpi, backend):
        assert Path(source).read_bytes() == b"matplotlib"
        calls.append((source, target, dpi))
        Path(target).write_bytes(b"converted")

    monkeypatch.setattr(plot, "_pdf_to_png", convert)
    plot.save_heatmap_outputs(figure, [png, pdf], 600)
    assert figure.saved == [pdf]
    assert calls == [(pdf, png, 600)]
    assert png.read_bytes() == b"converted"


def test_png_only_uses_and_removes_temporary_pdf(tmp_path, monkeypatch):
    figure = Figure()
    png = tmp_path / "plot.png"
    monkeypatch.setattr(plot, "_load_png_backend", lambda: object())
    source_paths = []

    def convert(source, target, dpi, backend):
        source_paths.append(Path(source))
        assert Path(source).is_file()
        Path(target).write_bytes(b"converted")

    monkeypatch.setattr(plot, "_pdf_to_png", convert)
    plot.save_heatmap_outputs(figure, png, 300)
    assert not source_paths[0].exists()
    assert list(tmp_path.iterdir()) == [png]


def test_missing_backend_falls_back(tmp_path, monkeypatch, caplog):
    def unavailable():
        raise OSError("libvips unavailable")

    monkeypatch.setattr(plot, "_load_png_backend", unavailable)
    figure = Figure()
    png, pdf = tmp_path / "plot.png", tmp_path / "plot.pdf"
    plot.save_heatmap_outputs(figure, [png, pdf], 600)
    assert figure.saved == [pdf, png]
    assert "cphasing[fast-plot]" in caplog.text


def test_conversion_error_falls_back(tmp_path, monkeypatch, caplog):
    caplog.set_level("DEBUG", logger=plot.__name__)
    monkeypatch.setattr(plot, "_load_png_backend", lambda: object())

    def fail(*args):
        raise RuntimeError("PNG encoder failed")

    monkeypatch.setattr(plot, "_pdf_to_png", fail)
    figure = Figure()
    png, pdf = tmp_path / "plot.png", tmp_path / "plot.pdf"
    plot.save_heatmap_outputs(figure, [png, pdf], 600)
    assert png.read_bytes() == b"matplotlib"
    assert "PNG encoder failed" in caplog.text


@pytest.mark.parametrize("transparent", [False, True])
def test_pdf_only_and_transparent_png_do_not_load_backend(tmp_path, monkeypatch, transparent):
    def unexpected():
        pytest.fail("Backend should not be loaded")

    monkeypatch.setattr(plot, "_load_png_backend", unexpected)
    figure = Figure()
    path = tmp_path / ("plot.png" if transparent else "plot.pdf")
    with matplotlib.rc_context({"savefig.transparent": transparent}):
        plot.save_heatmap_outputs(figure, path, 72)
    assert figure.saved == [path]


def test_real_conversion_matches_mupdf_pixels(tmp_path):
    mupdf = pytest.importorskip("pymupdf")
    pytest.importorskip("pyvips")
    from PIL import Image

    fig, ax = plt.subplots(figsize=(2, 2))
    ax.imshow([[0, 1], [2, 3]])
    ax.set_title("Heatmap")
    pdf, png = tmp_path / "plot.pdf", tmp_path / "plot.png"
    try:
        plot.save_heatmap_outputs(fig, [png, pdf], 150)
        with mupdf.open(pdf) as doc:
            pix = doc[0].get_pixmap(dpi=150, colorspace=mupdf.csRGB, alpha=False)
            with Image.open(png) as image:
                assert image.size == (pix.width, pix.height)
                assert image.convert("RGB").tobytes() == pix.samples
                assert image.info["dpi"][0] == pytest.approx(150, abs=0.1)
        assert not list(tmp_path.glob(".cphasing-*"))
    finally:
        plt.close(fig)


def test_failed_encoding_keeps_existing_png(tmp_path, monkeypatch):
    mupdf = pytest.importorskip("pymupdf")
    vips = pytest.importorskip("pyvips")
    pdf, png = tmp_path / "plot.pdf", tmp_path / "plot.png"
    with mupdf.open() as doc:
        doc.new_page(width=72, height=72)
        doc.save(pdf)
    png.write_bytes(b"existing")

    def fail(*args, **kwargs):
        raise RuntimeError("encoding interrupted")

    monkeypatch.setattr(vips.Image, "pngsave", fail, raising=False)
    with pytest.raises(RuntimeError, match="encoding interrupted"):
        plot._pdf_to_png(pdf, png, 72, (mupdf, vips))
    assert png.read_bytes() == b"existing"
    assert not list(tmp_path.glob(".cphasing-*"))


def test_tight_pdf_renders_heatmap_once_and_restores_draw(tmp_path, monkeypatch):
    fig, ax = plt.subplots(figsize=(2, 2))
    image = ax.imshow([[0, 1], [2, 3]], rasterized=True)
    make_image = image.make_image
    calls = []

    def measured(*args, **kwargs):
        calls.append(1)
        return make_image(*args, **kwargs)

    monkeypatch.setattr(image, "make_image", measured)
    try:
        fig.savefig(tmp_path / "reference.pdf", dpi=150, bbox_inches="tight")
        assert len(calls) == 2
        assert "draw" not in vars(fig) and "draw" not in vars(image)
        for index in range(2):
            calls.clear()
            plot.save_heatmap_outputs(fig, tmp_path / f"optimized{index}.pdf", 150)
            assert len(calls) == 1
            assert "draw" not in vars(fig) and "draw" not in vars(image)
        calls.clear()
        fig.savefig(tmp_path / "normal-again.pdf", dpi=150, bbox_inches="tight")
        assert len(calls) == 2
    finally:
        plt.close(fig)


@pytest.mark.parametrize("instance_draw", [False, True])
def test_failed_pdf_save_restores_instance_methods(tmp_path, monkeypatch, instance_draw):
    fig, ax = plt.subplots(figsize=(2, 2))
    image = ax.imshow([[0, 1], [2, 3]], rasterized=True)
    original_figure_draw, original_image_draw = fig.draw, image.draw
    if instance_draw:
        monkeypatch.setattr(image, "draw", original_image_draw)

    def fail(renderer):
        raise RuntimeError("layout interrupted")

    monkeypatch.setattr(fig, "draw", fail)
    try:
        with pytest.raises(RuntimeError, match="layout interrupted"):
            plot.save_heatmap_outputs(fig, tmp_path / "failed.pdf", 150)
        assert vars(fig)["draw"] is fail
        assert image.draw == original_image_draw
        assert ("draw" in vars(image)) == instance_draw
        monkeypatch.setattr(fig, "draw", original_figure_draw)
        plot.save_heatmap_outputs(fig, tmp_path / "recovered.pdf", 150)
        assert vars(fig)["draw"] == original_figure_draw
    finally:
        plt.close(fig)


@pytest.mark.parametrize("disable_mode", ["missing", "unchanged"])
def test_unknown_layout_callback_keeps_normal_rendering(tmp_path, monkeypatch, disable_mode):
    from matplotlib.backend_bases import RendererBase

    if disable_mode == "missing":
        monkeypatch.delattr(RendererBase, "_draw_disabled")
    else:
        monkeypatch.setattr(RendererBase, "_draw_disabled", lambda self: nullcontext())
    fig, ax = plt.subplots(figsize=(2, 2))
    image = ax.imshow([[0, 1], [2, 3]], rasterized=True)
    make_image = image.make_image
    calls = []

    def measured(*args, **kwargs):
        calls.append(1)
        return make_image(*args, **kwargs)

    monkeypatch.setattr(image, "make_image", measured)
    try:
        plot.save_heatmap_outputs(fig, tmp_path / "normal.pdf", 150)
        assert len(calls) == 2
        assert "draw" not in vars(fig) and "draw" not in vars(image)
    finally:
        plt.close(fig)


def test_first_actual_draw_is_not_skipped(tmp_path, monkeypatch):
    fig, ax = plt.subplots(figsize=(2, 2))
    image = ax.imshow([[0, 1], [2, 3]], rasterized=True)
    make_image = image.make_image
    calls = []

    def measured(*args, **kwargs):
        calls.append(1)
        return make_image(*args, **kwargs)

    monkeypatch.setattr(image, "make_image", measured)
    monkeypatch.setattr(fig, "savefig", lambda *args, **kwargs: fig.draw(fig.canvas.get_renderer()))
    try:
        plot._save_heatmap_pdf(fig, tmp_path / "single-draw.pdf", 150)
        assert len(calls) == 1
        assert "draw" not in vars(fig) and "draw" not in vars(image)
    finally:
        plt.close(fig)


@pytest.mark.parametrize("dpi,compression", [(150, 6), (300, 0), (72, 9)])
def test_optimized_export_matches_normal_pdf_and_png(tmp_path, monkeypatch, dpi, compression):
    mupdf = pytest.importorskip("pymupdf")
    vips = pytest.importorskip("pyvips")
    from PIL import Image
    from matplotlib.colors import LogNorm
    import numpy as np

    fig, ax = plt.subplots(figsize=(2.4, 2.2))
    artist = ax.imshow(np.arange(1, 101).reshape(10, 10), cmap="Reds",
                       norm=LogNorm(), rasterized=True)
    fig.colorbar(artist, ax=ax)
    ax.set_title("Heatmap")
    reference_pdf, reference_png = tmp_path / "reference.pdf", tmp_path / "reference.png"
    pdf, png = tmp_path / "optimized.pdf", tmp_path / "optimized.png"
    original_pngsave = vips.Image.pngsave
    encoding_options = []

    def pngsave(image, path, **kwargs):
        encoding_options.append(kwargs)
        return original_pngsave(image, path, **kwargs)

    monkeypatch.setattr(vips.Image, "pngsave", pngsave)
    try:
        with matplotlib.rc_context({"pdf.compression": compression}):
            fig.savefig(reference_pdf, dpi=dpi, bbox_inches="tight")
            plot._pdf_to_png(reference_pdf, reference_png, dpi, (mupdf, vips))
            plot.save_heatmap_outputs(fig, [png, pdf], dpi)
            assert matplotlib.rcParams["pdf.compression"] == compression
        assert encoding_options == [dict(compression=3, interlace=False, palette=False)] * 2
        assert png.read_bytes() == reference_png.read_bytes()
        with Image.open(png) as image:
            assert image.info["dpi"][0] == pytest.approx(dpi, abs=0.1)
        with mupdf.open(reference_pdf) as before, mupdf.open(pdf) as after:
            assert before[0].rect == after[0].rect
            assert before[0].get_text("words") == after[0].get_text("words")
            for render_dpi in [72, dpi]:
                a, b = [doc[0].get_pixmap(dpi=render_dpi, alpha=False) for doc in (before, after)]
                assert (a.width, a.height, a.samples) == (b.width, b.height, b.samples)
    finally:
        plt.close(fig)
