from pathlib import Path
import re
import html
import math
from PIL import Image, ImageDraw, ImageFont
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.opc.constants import RELATIONSHIP_TYPE as RT


BASE = Path(__file__).resolve().parent
FONT = '/System/Library/Fonts/Supplemental/Arial Unicode.ttf'
INK, BLUE, STROKE, PALE = '#17212C', '#214D6E', '#8195A4', '#F0F5F8'


class Diagram:
    def __init__(self, width, height):
        self.width, self.height = width, height
        self.im = Image.new('RGB', (width * 2, height * 2), 'white')
        self.d = ImageDraw.Draw(self.im)
        self.svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}" role="img">',
                    '<title>水稻单细胞多组学技术路线</title>',
                    '<rect width="100%" height="100%" fill="white"/>']

    def text(self, x, y, text, size=23, color=INK, anchor='middle', bold=False):
        font = ImageFont.truetype(FONT, size * 2)
        self.d.text((x * 2, y * 2), text, font=font, fill=color,
                    anchor={'middle': 'mm', 'start': 'lm'}[anchor], stroke_width=0)
        weight = 'bold' if bold else 'normal'
        self.svg.append(f'<text x="{x}" y="{y}" dominant-baseline="central" text-anchor="{anchor}" font-family="Arial Unicode MS, Noto Sans CJK SC, sans-serif" font-size="{size}" font-weight="{weight}" fill="{color}">{html.escape(text)}</text>')

    def line(self, points, color=STROKE, width=2, dash=False, arrow=False):
        pts = [(int(x * 2), int(y * 2)) for x, y in points]
        if dash:
            for (ax, ay), (bx, by) in zip(pts, pts[1:]):
                length = math.hypot(bx-ax, by-ay)
                if not length:
                    continue
                for offset in range(0, math.ceil(length), 28):
                    stop = min(offset+16, length)
                    self.d.line([(ax+(bx-ax)*offset/length, ay+(by-ay)*offset/length),
                                 (ax+(bx-ax)*stop/length, ay+(by-ay)*stop/length)],
                                fill=color, width=width*2)
        else:
            self.d.line(pts, fill=color, width=width * 2)
        d = ' '.join(f'{x},{y}' for x, y in points)
        ds = ' stroke-dasharray="8 6"' if dash else ''
        self.svg.append(f'<polyline points="{d}" fill="none" stroke="{color}" stroke-width="{width}"{ds}/>')
        if arrow:
            x1, y1 = points[-2]
            x, y = points[-1]
            a = math.atan2(y-y1, x-x1)
            tri = [(x, y), (x-12*math.cos(a-.5), y-12*math.sin(a-.5)),
                   (x-12*math.cos(a+.5), y-12*math.sin(a+.5))]
            self.d.polygon([(int(i*2), int(j*2)) for i,j in tri], fill=color)
            self.svg.append('<polygon points="'+' '.join(f'{i},{j}' for i,j in tri)+f'" fill="{color}"/>')

    def box(self, x, y, w, h, title, lines=(), accent=False, size=22):
        fill = PALE if accent else '#FFFFFF'
        self.d.rounded_rectangle((x*2,y*2,(x+w)*2,(y+h)*2), radius=14, fill=fill, outline=STROKE, width=2)
        self.svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="7" fill="{fill}" stroke="{STROKE}"/>')
        self.text(x+w/2, y+30, title, size+2, BLUE if accent else INK, bold=True)
        for j, t in enumerate(lines):
            self.text(x+w/2, y+64+j*30, t, size)

    def save(self, name):
        self.im.save(BASE / (name+'.png'))
        (BASE/(name+'.svg')).write_text('\n'.join(self.svg+['</svg>']), encoding='utf-8')


def routes():
    g = Diagram(1300, 1700)
    g.text(650,42,'论文全流程   从配对测序到生物学解释',34,BLUE,bold=True)
    g.text(650,82,'箭头表示数据依赖  下游专题按问题选择  A编号为作者脚本',22)
    g.box(270,118,760,118,'原始 RNA 和 ATAC FASTQ',
          ['同一细胞核的两种模态  +  水稻 MSU7 参考','Cell Ranger ARC 2.0.2  ·  A01'],True)
    g.line([(650,236),(650,282)],arrow=True)
    g.box(270,282,760,115,'计数与基础结果',
          ['Gene counts  +  Peak counts  +  ATAC fragments','raw / filtered H5  ·  barcode  ·  QC 报告'])
    g.line([(650,397),(650,429),(335,429),(335,464)],arrow=True)
    g.line([(650,429),(965,429),(965,464)],arrow=True)
    g.box(65,464,540,178,'RNA 分支  ·  A01–03',
          ['CellBender 去背景  →  ptrepack H5','Seurat QC  +  DoubletFinder 去双胞',
           '按样本处理  →  合并同组织重复','产物：可靠细胞的 RNA counts'],True)
    g.box(695,464,540,178,'ATAC 分支  ·  A04',
          ['Signac ChromatinAssay  +  fragments','检查 TSS 富集与核小体信号',
           '统一 peak 坐标  +  核对细胞 barcode','产物：与 RNA 配对的 ATAC 对象'],True)
    g.line([(335,642),(335,690)],arrow=True)
    g.line([(965,642),(965,690)],arrow=True)
    g.box(65,690,540,148,'RNA 降维与对齐  ·  A04–05',
          ['Normalize  →  HVG  →  Scale  →  PCA','Harmony 处理 RNA 低维表示','WNN 使用校正后 RNA 1:30 维'])
    g.box(695,690,540,148,'ATAC 降维与对齐  ·  A04–05',
          ['TF-IDF  →  选 peaks  →  SVD / LSI','Harmony 处理 ATAC 低维表示','WNN 使用校正后 ATAC 2:30 维'])
    g.line([(335,838),(335,872),(650,872),(650,908)],arrow=True)
    g.line([(965,838),(965,872),(650,872)])
    g.box(245,908,810,150,'联合图谱与细胞身份  ·  A04–05',
          ['Seurat WNN  →  联合 UMAP 与聚类',
           'marker 表达  +  解剖学  +  原位杂交支持注释',
           '输出：RNA / ATAC + sample + organ / stage + celltype'],True)
    g.line([(650,1058),(650,1100)],arrow=True)
    g.text(650,1130,'以下为并列专题  并非必须依次全部运行',28,BLUE)
    branches=[
        (65,1180,'表达与可及性','A06 相关性','A11 同类型组织差异'),
        (465,1180,'候选调控程序','A07 Signac / chromVAR','A08–09 pySCENIC'),
        (865,1180,'模块与模拟','A12 hdWGCNA','A10 CellOracle'),
        (65,1360,'发育状态与轨迹','A13 Monocle3','论文另有 Slingshot'),
        (465,1360,'跨物种与性状','A14 OrthoFinder / Seurat','论文另有 GWAS / ArchR'),
        (865,1360,'功能验证分支','A15 WT 与 LTPL120 scRNA','突变体与分子实验见论文')]
    for x,y,t,a,b in branches:g.box(x,y,370,142,t,[a,b],size=20)
    g.text(650,1555,'A16 是绘图工具  ·  A15 需要独立实验数据  ·  主流程注释含人工证据',21)
    g.text(650,1600,'图为论文方法概括  公开代码的路径  参数  标签和保存缺口见文档第14节',21)
    g.text(650,1650,'来源：s41586-025-09251-0  Methods PDF 11–13页  与本地作者 A01–A16',20)
    g.save('rice_paper_route')

    g=Diagram(1300,1430)
    g.text(650,45,'你的当前路线   两种预处理版本分别保存',34,BLUE,bold=True)
    g.box(250,95,800,110,'Cell Ranger ARC 结果',
          ['results/cellranger_arc/样本/outs/','保留 RNA / ATAC 原始计数与条形码'],True)
    g.line([(650,205),(650,236),(330,236),(330,272)],arrow=True)
    g.line([(650,236),(970,236),(970,272)],arrow=True)
    g.box(60,272,540,108,'原始输入路线',['Cell Ranger filtered RNA counts','U13 original'])
    g.box(700,272,540,140,'CellBender 输入路线',['raw H5 → U12 CellBender → ptrepack',
          'results/cellbender_qc/样本/outs/','U13 cellbender'])
    g.line([(330,380),(330,452)],arrow=True)
    g.line([(970,412),(970,452)],arrow=True)
    g.box(60,452,540,140,'Step13 输出  ·  每样本 Singlet',['Seurat QC  +  DoubletFinder',
          'results/step13_QC_DoubletFinder/','22 个样本对象列表'],True,size=20)
    g.box(700,452,540,140,'Step13 输出  ·  每样本 Singlet',['Seurat QC  +  DoubletFinder',
          'results/step13_CellBender_QC_DoubletFinder/','22 个样本对象列表'],True,size=20)
    g.line([(330,592),(330,638)],arrow=True)
    g.line([(970,592),(970,638)],arrow=True,dash=True)
    g.box(60,638,540,142,'现有 U14  ·  同组重复合并',
          ['22 个样本 → 11 个组织或时期',
           'RNA PCA / UMAP / 多 resolution',
           'results/step14_merge_replicates/'],True,size=21)
    g.box(700,638,540,142,'后续单独接入 U14',
          ['使用右侧 Step13 作为输入',
           '需要独立 Step14 输出目录',
           '当前脚本尚未配置此路线'],size=21)
    g.line([(330,780),(330,829)],arrow=True)
    g.line([(970,780),(970,829)],arrow=True,dash=True)
    g.box(60,829,540,150,'现有 U15  →  U15B  ·  作者 marker',
          ['读 Supplementary Table 2 used 表',
           'DotPlot / FeaturePlot  →  填写类型',
           '结果对象保留 sample + celltype'],True,size=21)
    g.box(700,829,540,150,'后续单独接入 U15  →  U15B',
          ['同步修改输入与结果目录',
           '相同的作者 marker 注释原则',
           '两路线不混在一起统计'],size=21)
    g.line([(330,979),(330,1024)],arrow=True)
    g.line([(970,979),(970,1024)],arrow=True,dash=True)
    for x in [60,700]:g.box(x,1024,540,150,'后续差异表达  ·  尚未实现',
          ['每条路线分别按 sample × celltype',
           '汇总 RNA counts  →  pseudobulk DE',
           '同类型比较  ·  保留真实生物学重复'],size=21)
    g.text(650,1224,'已报告原始 Step13 运行至 Finished  ·  未核验服务器全部输出和 CellBender 完成状态',21)
    g.text(650,1270,'左右只是预处理版本  不能作为新的生物学重复  ·  下游目录需分别配置',22)
    g.text(650,1320,'近期目标可由 RNA 路线完成  ·  ATAC / Harmony / WNN 属于进一步复现联合图谱',21)
    g.text(650,1380,'来源：当前 U12 U13 U14 U15 U15B 脚本  ·  2026-09-05',20)
    g.save('rice_user_route')


def hyperlink(p, label, url):
    rid=p.part.relate_to(url,RT.HYPERLINK,is_external=True)
    h=OxmlElement('w:hyperlink');h.set(qn('r:id'),rid)
    r=OxmlElement('w:r');pr=OxmlElement('w:rPr')
    col=OxmlElement('w:color');col.set(qn('w:val'),'214D6E');pr.append(col)
    r.append(pr);t=OxmlElement('w:t');t.text=label;r.append(t);h.append(r);p._p.append(h)


def rich(p, text):
    for part in re.split(r'(\*\*.*?\*\*|`[^`]+`|\[[^\]]+\]\(https?://[^)]+\))',text):
        if not part:continue
        m=re.fullmatch(r'\[([^\]]+)\]\((https?://[^)]+)\)',part)
        if m:hyperlink(p,m[1],m[2])
        else:
            r=p.add_run(part[2:-2] if part.startswith('**') else part[1:-1] if part.startswith('`') else part)
            if part.startswith('**'):r.bold=True
            if part.startswith('`'):r.font.name='Consolas';r.font.size=Pt(9)


def style_font(style, name='Arial Unicode MS', size=11, bold=False):
    style.font.name=name;style.font.size=Pt(size);style.font.bold=bold
    style.font.color.rgb=RGBColor(0,0,0)
    rPr=style.element.get_or_add_rPr()
    rf=rPr.find(qn('w:rFonts'))
    if rf is None:rf=OxmlElement('w:rFonts');rPr.insert(0,rf)
    for attr in list(rf.attrib):
        if 'theme' in attr.lower():
            del rf.attrib[attr]
    for attr in ('ascii','hAnsi','eastAsia','cs'):rf.set(qn('w:'+attr),name)


def build_docx():
    doc=Document(); sec=doc.sections[0]
    sec.page_width=Inches(8.5);sec.page_height=Inches(11)
    sec.top_margin=Inches(.7);sec.bottom_margin=Inches(.7)
    sec.left_margin=Inches(.75);sec.right_margin=Inches(.75)
    sec.header_distance=Inches(.28);sec.footer_distance=Inches(.3)
    normal=doc.styles['Normal'];style_font(normal,size=11)
    normal.paragraph_format.line_spacing=1.15
    normal.paragraph_format.space_after=Pt(7)
    normal.paragraph_format.widow_control=True
    for name,size in [('Title',25),('Subtitle',11),('Heading 1',17),('Heading 2',13),('Heading 3',11.5)]:
        style_font(doc.styles[name],size=size,bold=name not in ('Subtitle',))
        doc.styles[name].paragraph_format.space_before=Pt(12 if name!='Title' else 0)
        doc.styles[name].paragraph_format.space_after=Pt(8)
    title_border=doc.styles['Title'].element.find('.//'+qn('w:pBdr'))
    if title_border is not None:
        title_border.getparent().remove(title_border)
    for name in ['Heading 1','Heading 2','Heading 3']:
        doc.styles[name].paragraph_format.keep_with_next=True
    for name in ['List Bullet','List Number']:
        style_font(doc.styles[name],size=10.5)
        doc.styles[name].paragraph_format.space_after=Pt(5)
    code=doc.styles.add_style('CodeBlock',1);style_font(code,size=9)
    code.paragraph_format.line_spacing=1.1;code.paragraph_format.space_after=Pt(3)
    caption=doc.styles['Caption'];style_font(caption,size=9)
    caption.paragraph_format.space_after=Pt(9)
    hdr=sec.header.paragraphs[0];hdr.text='水稻单细胞多组学  |  论文与代码技术指南'
    hdr.style=doc.styles['Caption']
    for r in hdr.runs:r.font.color.rgb=RGBColor(0,0,0)
    foot=sec.footer.paragraphs[0];foot.alignment=WD_ALIGN_PARAGRAPH.RIGHT
    r=foot.add_run('2026-09-05   ·   ');r.font.size=Pt(9)
    field=OxmlElement('w:fldSimple');field.set(qn('w:instr'),'PAGE');foot._p.append(field)
    text=(BASE/'rice_multiomics_technical_guide.md').read_text()
    lines=text.splitlines();i=0;in_code=False
    while i<len(lines):
        line=lines[i]
        if line.startswith('```'):in_code=not in_code;i+=1;continue
        if not line.strip():i+=1;continue
        if in_code:
            p=doc.add_paragraph(line,'CodeBlock');i+=1;continue
        if line.startswith('|'):
            rows=[]
            while i<len(lines) and lines[i].startswith('|'):
                rr=[s.strip() for s in lines[i].strip('|').split('|')]
                if not all(re.fullmatch(r'[- :]+',s) for s in rr):rows.append(rr)
                i+=1
            table=doc.add_table(rows=0,cols=len(rows[0]));table.alignment=WD_TABLE_ALIGNMENT.CENTER
            table.autofit=False
            widths=[.65,2.22,4.13]
            for col,w in zip(table.columns,widths):col.width=Inches(w)
            for idx,rr in enumerate(rows):
                cells=table.add_row().cells
                for c,w,txt in zip(cells,widths,rr):
                    c.width=Inches(w);c.vertical_alignment=WD_CELL_VERTICAL_ALIGNMENT.CENTER
                    pr=c._tc.get_or_add_tcPr()
                    borders=OxmlElement('w:tcBorders')
                    for edge in ['top','left','bottom','right']:
                        e=OxmlElement('w:'+edge);e.set(qn('w:val'),'single');e.set(qn('w:sz'),'4');e.set(qn('w:color'),'D9D9D9');borders.append(e)
                    pr.append(borders)
                    mar=OxmlElement('w:tcMar')
                    for edge in ['top','left','bottom','right']:
                        e=OxmlElement('w:'+edge);e.set(qn('w:w'),'95');e.set(qn('w:type'),'dxa');mar.append(e)
                    pr.append(mar)
                    sh=OxmlElement('w:shd');sh.set(qn('w:fill'),'214D6E' if idx==0 else 'F4F7F9' if idx%2==0 else 'FFFFFF');pr.append(sh)
                    p=c.paragraphs[0];p.paragraph_format.space_after=Pt(0);p.paragraph_format.line_spacing=1.1
                    r=p.add_run(txt);r.font.size=Pt(9.5)
                    if idx==0:r.font.color.rgb=RGBColor(255,255,255);r.bold=True
                trpr=table.rows[-1]._tr.get_or_add_trPr()
                if idx==0:trpr.append(OxmlElement('w:tblHeader'))
                trpr.append(OxmlElement('w:cantSplit'))
            doc.add_paragraph();continue
        m=re.match(r'!\[(.*?)\]\((.*?)\)',line)
        if m:
            p=doc.add_paragraph();p.alignment=WD_ALIGN_PARAGRAPH.CENTER
            p.paragraph_format.keep_with_next=True
            width=Inches(6.15 if m[2]=='rice_paper_route.png' else 6.35)
            r=p.add_run();inline=r.add_picture(str(BASE/m[2]),width=width)
            inline._inline.docPr.set('descr',m[1]);i+=1;continue
        if line.startswith('# '):
            doc.add_paragraph(line[2:],'Title');i+=1;continue
        if line.startswith('## '):
            title=line[3:]
            p=doc.add_paragraph(title,'Heading 1')
            if title.split(' ', 1)[0] in ('2', '3', '10', '11', '12', '16'):
                p.paragraph_format.page_break_before=True
            i+=1;continue
        if line.startswith('### '):
            p=doc.add_paragraph(line[4:],'Heading 2')
            if line[4:] in ('两条路线的目录与对象', '作者源码索引'):
                p.paragraph_format.page_break_before=True
            i+=1;continue
        if line.startswith('- '):
            p=doc.add_paragraph(style='List Bullet');rich(p,line[2:]);i+=1;continue
        p=doc.add_paragraph(style='Caption' if line.startswith(('图 1 ','图 2 ')) else 'Normal')
        rich(p,line);i+=1
    doc.core_properties.title='水稻单细胞多组学技术路线与代码解读'
    doc.core_properties.subject='论文方法 作者源码 当前实现'
    doc.core_properties.author=''
    doc.core_properties.keywords='rice, Seurat, CellBender, DoubletFinder, marker, WNN'
    doc.save(BASE/'水稻单细胞多组学技术路线与代码解读.docx')


if __name__=='__main__':
    routes()
    build_docx()
    print('Created route figures and DOCX in',BASE)
