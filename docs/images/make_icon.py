# SPDX-License-Identifier: GPL-3.0-or-later
"""Make the Windows icons ``hxex_icon.ico`` (light) and ``hxex_icon_dark.ico`` (dark).

Each renders the matching logo SVG (``hxex_logo.svg``, ``hxex_logo_dark.svg``; see
``make_logo.py``) on a transparent background, at 16 to 256 px. The light icon (dark ink)
is for light backgrounds, the dark icon (pale ink) for dark ones. Both are also copied to
``src/hxex/gui/icons/``, so an installed hxex has them for a Windows desktop shortcut
(docs/guide/install.md; tests/test_gui_session.py checks the copies are the same).

Needs PySide6 (the ``gui`` extra) and Pillow (installed with matplotlib)::

    python docs/images/make_icon.py
"""

from pathlib import Path

from PIL import Image
from PySide6.QtCore import QRectF
from PySide6.QtGui import QGuiApplication, QImage, QPainter
from PySide6.QtSvg import QSvgRenderer

HERE = Path(__file__).resolve().parent
ICONS = HERE.parents[1] / "src" / "hxex" / "gui" / "icons"  # the package's copies
SIZES = [(s, s) for s in (16, 24, 32, 48, 64, 128, 256)]
THEMES = {  # icon: logo
    "hxex_icon": "hxex_logo.svg",
    "hxex_icon_dark": "hxex_logo_dark.svg",
}
N = 256  # drawn at the largest size, then reduced
FILL = 0.94  # the logo's width as a fraction of the canvas


def draw(logo: str, out: Path) -> None:
    renderer = QSvgRenderer(str(HERE / logo))
    box = renderer.viewBoxF()
    image = QImage(N, N, QImage.Format.Format_ARGB32)
    image.fill(0)
    painter = QPainter(image)
    painter.setRenderHint(QPainter.RenderHint.Antialiasing)
    side = max(box.width(), box.height())
    w, h = FILL * N * box.width() / side, FILL * N * box.height() / side
    renderer.render(painter, QRectF((N - w) / 2, (N - h) / 2, w, h))
    painter.end()
    buffer = image.constBits().tobytes()
    Image.frombuffer("RGBA", (N, N), buffer, "raw", "BGRA", 0, 1).save(out, sizes=SIZES)


if __name__ == "__main__":
    app = QGuiApplication([])
    for name, logo in THEMES.items():
        draw(logo, HERE / f"{name}.ico")
        (ICONS / f"{name}.ico").write_bytes((HERE / f"{name}.ico").read_bytes())
        print("wrote", HERE / f"{name}.ico", "and its copy in", ICONS)
