#!/usr/bin/env python3
"""Place each peptide PNG as a separate inline picture in a 5 x 10 A4 DOCX."""
import argparse
import csv
from pathlib import Path

from docx import Document
from docx.shared import Mm, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT, WD_ROW_HEIGHT_RULE
from docx.oxml import OxmlElement
from docx.oxml.ns import qn


def add_field(paragraph, name):
    field = OxmlElement('w:fldSimple')
    field.set(qn('w:instr'), name)
    run, props, size, text = OxmlElement('w:r'), OxmlElement('w:rPr'), OxmlElement('w:sz'), OxmlElement('w:t')
    size.set(qn('w:val'), '12')
    props.append(size)
    text.text = '1'
    run.extend([props, text])
    field.append(run)
    paragraph._p.append(field)


def build_word(folder, output_file):
    folder, output_file = Path(folder), Path(output_file)
    with (folder/'peptide_image_index.csv').open(encoding='utf-8-sig', newline='') as handle:
        entries = list(csv.DictReader(handle))
    document = Document()
    # Remove the stock template's decorative Title rule.
    for border in document.styles.element.xpath('.//w:pBdr'):
        border.getparent().remove(border)
    section = document.sections[0]
    section.page_width, section.page_height = Mm(210), Mm(297)
    section.top_margin = section.bottom_margin = Mm(10)
    section.left_margin = section.right_margin = Mm(10)
    section.header_distance = section.footer_distance = Mm(3)
    normal = document.styles['Normal']
    normal.font.name, normal.font.size, normal.font.color.rgb = 'Arial', Pt(1), RGBColor(0,0,0)
    normal.paragraph_format.space_before = normal.paragraph_format.space_after = Pt(0)
    for name in ['Title', 'Header', 'Footer']:
        document.styles[name].font.name = 'Arial'
        document.styles[name].font.color.rgb = RGBColor(0,0,0)
    document.styles['Header'].font.size = Pt(7)
    document.styles['Footer'].font.size = Pt(6)
    title = document.styles['Title']
    title.font.size = Pt(7)
    title.paragraph_format.space_before = title.paragraph_format.space_after = Pt(0)
    header = section.header.paragraphs[0]
    header.style = title
    header.alignment = WD_ALIGN_PARAGRAPH.CENTER
    header.add_run('AAV8 4C Supplementary Uptake Profiles')
    footer = section.footer.paragraphs[0]
    footer.alignment = WD_ALIGN_PARAGRAPH.CENTER
    footer.paragraph_format.space_before = footer.paragraph_format.space_after = Pt(0)
    footer.add_run('Uptake Da  Full blue  Empty red    Page ')
    add_field(footer, 'PAGE')
    footer.add_run(' of ')
    add_field(footer, 'NUMPAGES')
    for run in footer.runs:
        run.font.size = Pt(6)
        run.font.color.rgb = RGBColor(0,0,0)
    no_compress = OxmlElement('w:doNotAutoCompressPictures')
    document.settings.element.append(no_compress)
    for page_start in range(0, len(entries), 50):
        if page_start:
            document.add_page_break()
        page_entries = entries[page_start:page_start+50]
        rows = (len(page_entries)+4)//5
        table = document.add_table(rows=rows, cols=5)
        table.alignment = WD_TABLE_ALIGNMENT.CENTER
        table.autofit = False
        for column in table.columns:
            column.width = Mm(38)
        table_properties = table._tbl.tblPr
        borders = OxmlElement('w:tblBorders')
        for side in ['top', 'left', 'bottom', 'right', 'insideH', 'insideV']:
            border = OxmlElement(f'w:{side}')
            for key, value in [('val','single'), ('sz','2'), ('color','D9D9D9')]:
                border.set(qn('w:'+key), value)
            borders.append(border)
        table_properties.append(borders)
        margins = OxmlElement('w:tblCellMar')
        for side in ['top', 'left', 'bottom', 'right']:
            margin = OxmlElement(f'w:{side}')
            margin.set(qn('w:w'), '14')
            margin.set(qn('w:type'), 'dxa')
            margins.append(margin)
        table_properties.append(margins)
        for row in table.rows:
            row.height, row.height_rule = Mm(26.2), WD_ROW_HEIGHT_RULE.AT_LEAST
            row._tr.get_or_add_trPr().append(OxmlElement('w:cantSplit'))
        for position, entry in enumerate(page_entries):
            cell = table.cell(position//5, position%5)
            cell.width = Mm(38)
            cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
            paragraph = cell.paragraphs[0]
            fmt = paragraph.paragraph_format
            fmt.space_before = fmt.space_after = Pt(0)
            fmt.line_spacing_rule = WD_LINE_SPACING.AT_LEAST
            fmt.line_spacing = Pt(1)
            fmt.keep_together, fmt.keep_with_next, fmt.widow_control = True, False, False
            paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
            run = paragraph.add_run()
            run.font.size = Pt(1)
            picture = run.add_picture(str(folder/'individual_png'/entry['filename']), width=Mm(34.4), height=Mm(25.8))
            description = f"{entry['index']} {entry['protein']} {entry['start']}-{entry['end']} {entry['sequence']}"
            picture._inline.docPr.set('name', entry['filename'])
            picture._inline.docPr.set('descr', description)
    document.add_paragraph()
    output_file.parent.mkdir(parents=True, exist_ok=True)
    document.save(output_file)
    print(f'{len(entries)} independent inline pictures -> {output_file.resolve()}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input_folder', type=Path)
    parser.add_argument('output_file', type=Path)
    args = parser.parse_args()
    build_word(args.input_folder, args.output_file)
