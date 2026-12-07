#!/usr/bin/env python3
"""Combine A4 uptake sheets into an exactly A4-sized raster PDF at target dpi."""
import argparse
import json
from pathlib import Path

from PIL import Image
from reportlab.lib.pagesizes import A4
from reportlab.lib.utils import ImageReader
from reportlab.pdfgen.canvas import Canvas


def make_pdf(input_dir, output_file, dpi=100):
    input_dir, output_file = Path(input_dir), Path(output_file)
    pages = sorted(input_dir.glob('*_uptake_Da_A4_p*.png'))
    if not pages:
        raise ValueError('No A4 uptake PNG pages found.')
    settings = json.loads((input_dir / 'plot_settings.json').read_text())
    if len(pages) != settings['pages']:
        raise ValueError('Page count does not match the peptide index.')
    width_px, height_px = round(210 / 25.4 * dpi), round(297 / 25.4 * dpi)
    output_file.parent.mkdir(parents=True, exist_ok=True)
    canvas = Canvas(str(output_file), pagesize=A4, pageCompression=1)
    canvas.setTitle('AAV8 4C Uptake (Da) - A4 5 x 10')
    canvas.setSubject(f'{settings["peptides"]} peptides; A4 portrait; {dpi} dpi raster pages; Full blue, Empty red')
    for source in pages:
        with Image.open(source) as original:
            page = original.convert('RGB').resize((width_px, height_px), Image.Resampling.LANCZOS)
        canvas.drawImage(ImageReader(page), 0, 0, width=A4[0], height=A4[1])
        canvas.showPage()
    canvas.save()
    print(f'{len(pages)} pages; A4 210 x 297 mm; raster {width_px} x {height_px} px at {dpi} dpi')
    print(output_file.resolve())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input_dir', type=Path)
    parser.add_argument('output_file', type=Path)
    parser.add_argument('--dpi', type=int, default=100)
    args = parser.parse_args()
    if not 72 <= args.dpi <= 1200:
        parser.error('dpi must be between 72 and 1200.')
    make_pdf(args.input_dir, args.output_file, args.dpi)
