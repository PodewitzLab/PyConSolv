"""Rebuild the 1.1 Word and PDF manuals. Requires Pandoc 3, python-docx and LibreOffice."""
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from urllib.parse import urljoin

from docx import Document
from docx.enum.style import WD_STYLE_TYPE
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt, RGBColor

SOURCE = Path(__file__).resolve().parents[1] / 'Manual' / 'Manual_v1.1.md'
WEB = 'https://github.com/Lapsis-glitch/PyConSolv/blob/1.1/Manual/'


def tag(parent, name, **attrs):
    child = OxmlElement('w:' + name)
    for key, value in attrs.items():
        child.set(qn('w:' + key), value)
    parent.append(child)


def format_manual(doc):
    doc.core_properties.title = doc.paragraphs[0].text
    doc.core_properties.author = 'PyConSolv contributors'
    for link in doc.part.rels.values():
        if link.is_external:
            link._target = urljoin(WEB, link.target_ref)

    section = doc.sections[0]
    section.page_width, section.page_height = Inches(8.5), Inches(11)
    section.left_margin = section.right_margin = Inches(1)
    section.top_margin = section.bottom_margin = Inches(1)
    section.header_distance = section.footer_distance = Inches(.48)
    section.different_first_page_header_footer = True
    header = section.header.paragraphs[0].add_run(doc.core_properties.title)
    header.font.color.rgb = RGBColor.from_string('325E71')
    header.font.size = Pt(10)
    for footer in (section.first_page_footer, section.footer):
        paragraph = footer.paragraphs[0]
        paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
        tag(paragraph._p, 'fldSimple', instr='PAGE')

    # Pandoc emits the SourceCode paragraph ID even when highlighting is off.
    styles = {s.name: s for s in doc.styles}
    if 'Source Code' not in styles:
        styles['Source Code'] = doc.styles.add_style('Source Code', WD_STYLE_TYPE.PARAGRAPH)
    for name, size in [('Normal', 12), ('Heading 1', 19), ('Heading 2', 17),
                       ('Heading 3', 14), ('Compact', 11), ('Verbatim Char', 10)]:
        style = styles[name]
        style.font.name = 'Liberation Mono' if name == 'Verbatim Char' else 'Times New Roman'
        style.font.size = Pt(size)
        style.font.color.rgb = RGBColor.from_string('000000')
        fonts = style.element.rPr.rFonts
        for attribute in list(fonts.attrib):
            if 'theme' in attribute.lower():
                del fonts.attrib[attribute]
    styles['Hyperlink'].font.color.rgb = RGBColor.from_string('07597B')
    styles['Hyperlink'].font.underline = True
    styles['Heading 2'].paragraph_format.page_break_before = True
    styles['Body Text'].paragraph_format.line_spacing = 1.08
    for name, before, after in [('Heading 1', 0, 8), ('Heading 2', 0, 8),
                                ('Heading 3', 9, 5), ('Body Text', 6, 6),
                                ('Compact', 3, 3), ('Source Code', 3, 8)]:
        style = styles[name].paragraph_format
        style.space_before, style.space_after = Pt(before), Pt(after)
    code = styles['Source Code']
    code.paragraph_format.keep_together = True
    code.paragraph_format.left_indent = Pt(7)
    code.paragraph_format.line_spacing = Pt(14)
    tag(code.element.get_or_add_pPr(), 'shd', fill='EFF4F6')
    for p in doc.paragraphs:
        if p._p.xpath('.//w:drawing'):
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p.paragraph_format.keep_with_next = True

    for table in doc.tables:
        table.autofit = False
        widths = [2.4, 4.1] if len(table.columns) == 2 else [6.5 / len(table.columns)] * len(table.columns)
        for column, width in zip(table.columns, widths):
            column.width = Inches(width)
        for i, row in enumerate(table.rows):
            tag(row._tr.get_or_add_trPr(), 'cantSplit')
            for cell, width in zip(row.cells, widths):
                cell.width = Inches(width)
                props = cell._tc.get_or_add_tcPr()
                tag(props, 'shd', fill='DCEAF0' if not i else 'F5F8F9' if i % 2 == 0 else 'FFFFFF')
                borders = OxmlElement('w:tcBorders')
                for edge in ('top', 'left', 'bottom', 'right'):
                    tag(borders, edge, val='single', sz='4', color='D9D9D9')
                props.append(borders)
                if i == 0:
                    for p in cell.paragraphs:
                        p.paragraph_format.keep_with_next = True
                        for run in p.runs:
                            run.bold = True


def main():
    with TemporaryDirectory(dir=SOURCE.parent) as work:
        base = Path(work) / SOURCE.name
        word = base.with_suffix('.docx')
        subprocess.run(['pandoc', '-f', 'gfm', '--no-highlight', SOURCE.name, '-o', word],
                       cwd=SOURCE.parent, check=True)
        doc = Document(word)
        format_manual(doc)
        doc.save(word)
        profile = (base.parent / 'profile').as_uri()
        subprocess.run(['soffice', '-env:UserInstallation=' + profile, '--headless',
                        '--convert-to', 'pdf', '--outdir', work, word], check=True)
        for path in (base.with_suffix('.pdf'), word):
            path.replace(SOURCE.parent / path.name)


if __name__ == '__main__':
    main()
