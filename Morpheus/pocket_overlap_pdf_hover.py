"""Add per-cell residue tooltips to an EXISTING four-panel vector PDF.
No reordering, rerendering, JavaScript, or modification of input files.
Click a positive-overlap cell for full residue details in an appended PDF page.
Requires PyMuPDF, Biopython, and the existing renderer dependencies.
"""
import argparse
import csv
import hashlib
import itertools
import json
import math
import textwrap
from collections import defaultdict
from pathlib import Path
import fitz
from Bio import SeqIO
from csv_heatmap_ordered import colormap
from pocket_overlap_interactive import EVAN, METHODS, PAIRS, table


def read_residues(path):
    result={}
    with path.open(encoding='utf-8-sig',newline='') as f:
        for row in csv.DictReader(f,delimiter='\t'):
            rs=set(map(int,filter(None,row['residues'].split(','))))
            if len(rs)!=int(row['residue_count']) or row['pocket_id'] in result:
                raise ValueError('Invalid residue table')
            result[row['pocket_id']]=rs
    return result


def percentage(a,b):
    return 100*len(a&b)/min(len(a),len(b))


def rectangle(d):
    # Only filled axis-aligned quadrilaterals, excluding text/lines/images.
    if d.get('fill') is None:
        return None
    rect=d['rect']
    if rect.width<=0 or rect.height<=0:
        return None
    corners=[(rect.x0,rect.y0),(rect.x0,rect.y1),(rect.x1,rect.y0),(rect.x1,rect.y1)]
    for item in d['items']:
        if item[0]=='re':
            continue
        if item[0]!='l':
            return None
        for pt in item[1:]:
            if min(math.hypot(pt.x-x,pt.y-y) for x,y in corners)>.03:
                return None
    return rect


def locate_grid(page,panel,rows,cols,values):
    """Identify actual vector cell rectangles; fail closed on ambiguous geometry."""
    groups=defaultdict(list)
    for d in page.get_drawings():
        r=rectangle(d)
        if r is None:
            continue
        x,y=(r.x0+r.x1)/2,(r.y0+r.y1)/2
        quadrant=('top' if y<page.rect.height/2 else 'bottom',
                  'left' if x<page.rect.width/2 else 'right')
        target={'B':('top','right'),'C':('bottom','left'),'D':('bottom','right')}[panel]
        if quadrant!=target:
            continue
        groups[(round(r.width,2),round(r.height,2))].append((r,d['fill']))
    matches=[]
    cmap=colormap(None)
    for cells in groups.values():
        if len(cells)!=len(rows)*len(cols):
            continue
        xs=sorted(set(round((r.x0+r.x1)/2,2) for r,c in cells))
        ys=sorted(set(round((r.y0+r.y1)/2,2) for r,c in cells))
        if len(xs)!=len(cols) or len(ys)!=len(rows):
            continue
        grid={}
        for r,color in cells:
            i=ys.index(round((r.y0+r.y1)/2,2));j=xs.index(round((r.x0+r.x1)/2,2))
            grid[i,j]=r
            v=values[i][j]
            expected=cmap(float('nan') if v is None else v/100)[:3]
            if len(color)!=3 or max(abs(a-b) for a,b in zip(color,expected))>.025:
                break
        else:
            if len(grid)==len(rows)*len(cols):
                matches.append(grid)
    if len(matches)!=1:
        raise ValueError(f'Cannot uniquely identify panel {panel} grid in the PDF ({len(matches)} matches). No output PDF written. Use the original V3 vector composite PDF.')
    return matches[0]


def details(a,b,third,rs,sequence,pair_methods,panel,i,j):
    def labels(s):
        return ', '.join(sequence[n-1]+str(n) for n in sorted(s)) or 'None'
    ab=rs[a]&rs[b]
    lines=[f'Panel {panel}; row {i+1}, column {j+1}',
           f'{pair_methods[0]} {a} / {pair_methods[1]} {b}',
           f'Pair overlap: {percentage(rs[a],rs[b]):.8g}% ; shared residues: {len(ab)}',
           f'{a} ({len(rs[a])} residues): {labels(rs[a])}',
           f'{b} ({len(rs[b])} residues): {labels(rs[b])}',
           f'Pair intersection ({len(ab)}): {labels(ab)}']
    if third is not None:
        c=third
        lines += [f'Best third-method pocket: {c}',
                  'Selection: maximum mean overlap to the two hovered pockets; ties use summed shared counts, then triple count, then ID.',
                  f'{c} ({len(rs[c])} residues): {labels(rs[c])}',
                  f'{a} / {c}: {percentage(rs[a],rs[c]):.8g}%; shared {len(rs[a]&rs[c])}: {labels(rs[a]&rs[c])}',
                  f'{b} / {c}: {percentage(rs[b],rs[c]):.8g}%; shared {len(rs[b]&rs[c])}: {labels(rs[b]&rs[c])}',
                  f'Three-way intersection ({len(ab&rs[c])}): {labels(ab&rs[c])}']
    else:
        lines.append('No third-method pocket available.')
    lines+=['100% means containment in the smaller pocket, not necessarily identical pockets.',
            'Positions use the 1-based merged GenBank sequence. Third-pocket selection does not alter matrix order.']
    return '\n\n'.join(lines)


def append_detail(doc,text,protein):
    lines=[]
    for paragraph in text.split('\n'):
        lines.extend(textwrap.wrap(paragraph,96) or [''])
    first=len(doc)
    for start in range(0,len(lines),65):
        page=doc.new_page(width=595,height=842)
        page.insert_text((35,25),protein+' pocket residues - click here to return to the heatmaps',fontsize=9)
        page.insert_link({'kind':fitz.LINK_GOTO,'from':fitz.Rect(30,10,565,35),'page':0})
        for k,line in enumerate(lines[start:start+65]):
            page.insert_text((35,53+11*k),line,fontsize=9,fontname='cour')
    return first


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--protein',default='AK2')
    p.add_argument('--ordered-root',type=Path,default=EVAN/'Pocket_Overlap_Ordered_v3_WSL_all_fullresidues_min50_20261021_144447')
    p.add_argument('--figure-root',type=Path,default=EVAN/'Figures/Pocket_Overlap_Morpheus_v3_WSL_all_fullresidues_min50_20261021_144447')
    p.add_argument('--residue-root',type=Path,default=EVAN/'Pocket_Overlap_Complete_v2_WSL_all_20261013_141015/QC')
    p.add_argument('--genbank-root',type=Path,default=EVAN/'Genebank_Annotations/merge_AFB_Fpock_DGSite_ASpock_45nm/Fpockt')
    p.add_argument('--out-dir',required=True,type=Path)
    args=p.parse_args()
    if not args.protein.isalnum():
        p.error('Invalid protein identifier')
    if args.out_dir.exists():
        p.error('Output directory exists; choose a new directory')
    name=args.protein
    folder=args.ordered_root/name
    stem=f'{name}_structure_and_pairwise_pocket_overlap_comparisons_ordered_percentage'
    source=args.figure_root/name/(stem+'.pdf')
    sources=[source,folder/f'{name}_overlap_order_qc.json',args.residue_root/name/f'{name}_complete_pocket_residues.tsv',args.genbank_root/f'{name}.gb',args.figure_root/name/(stem+'_composite_qc.json')]
    qc=json.loads(sources[1].read_text())
    render_qc=json.loads(sources[4].read_text())
    if qc.get('status')!='complete' or render_qc.get('status')!='complete':
        raise ValueError('Source QC is incomplete')
    orders=qc['orders']
    rs=read_residues(sources[2])
    sequence=str(SeqIO.read(sources[3],'genbank').seq)
    for method in METHODS:
        for id in orders[method]:
            if not rs[id] or min(rs[id])<1 or max(rs[id])>len(sequence):
                raise ValueError('Invalid residue sequence coordinates')
    doc=fitz.open(source)
    if len(doc)!=1 or doc.is_encrypted:
        raise ValueError('Expected a one-page unencrypted vector composite')
    cells=[]
    for letter,(a,b) in zip('BCD',PAIRS):
        path=folder/f'{name}_{a}_{b}_ordered_percentage.csv'
        countpath=folder/f'{name}_{a}_{b}_ordered_counts.csv'
        sources.extend([path,countpath])
        panels=[x for x in render_qc['panels'] if Path(x['input']).name==path.name]
        if len(panels)!=1 or hashlib.sha256(path.read_bytes()).hexdigest()!=panels[0]['sha256']:
            raise ValueError('Figure source percentage hash differs from current matrix')
        rows,cols,values=table(path)
        cr,cc,counts=table(countpath)
        if rows!=orders[a] or cols!=orders[b] or cr!=rows or cc!=cols:
            raise ValueError('Matrix/QC axes differ')
        if not rows or not cols:
            continue
        grid=locate_grid(doc[0],letter,rows,cols,values)
        third_method=next(m for m in METHODS if m not in (a,b))
        for i,left in enumerate(rows):
            for j,right in enumerate(cols):
                actual=len(rs[left]&rs[right]);expected=percentage(rs[left],rs[right])
                if counts[i][j] is None or counts[i][j]!=actual or values[i][j] is None or not math.isclose(values[i][j],expected,abs_tol=1e-8):
                    raise ValueError('Residue sets differ from pairwise matrices')
                options=orders[third_method]
                third=min(options,key=lambda c:(-round((percentage(rs[left],rs[c])+percentage(rs[right],rs[c]))/2,10),
                          -(len(rs[left]&rs[c])+len(rs[right]&rs[c])),
                          -len(rs[left]&rs[right]&rs[c]),c)) if options else None
                cells.append({'panel':letter,'row':i+1,'column':j+1,'left':left,'right':right,
                              'third':third,'rect':list(grid[i,j]),'shared':actual,
                              'text':details(left,right,third,rs,sequence,(a,b),letter,i,j)})
    # Build a navigable full-text fallback for positive overlaps. Widgets stay on page 1.
    for item in cells:
        item['detail_page']=append_detail(doc,item['text'],name) if item['shared']>0 else None
    page=doc[0]
    for index,item in enumerate(cells):
        w=fitz.Widget()
        w.field_name=f'{name}_{item["panel"]}_{item["row"]}_{item["column"]}'
        w.field_type=fitz.PDF_WIDGET_TYPE_BUTTON
        w.field_flags=fitz.PDF_BTN_FIELD_IS_PUSHBUTTON
        w.rect=fitz.Rect(item['rect'])
        w.field_label=item['text']+'\n\nClick for full details.' if item['detail_page'] is not None else item['text']
        w.button_caption=''
        w.border_width=0
        w.border_color=None
        w.fill_color=None
        added=page.add_widget(w)
        if item['detail_page'] is not None:
            ref=doc.page_xref(item['detail_page'])
            doc.xref_set_key(added.xref,'A',f'<</S/GoTo/D[{ref} 0 R /Fit]>>')
    args.out_dir.mkdir(parents=True)
    target=args.out_dir/(stem+'_residue_hover.pdf')
    doc.save(target,garbage=4,deflate=True)
    doc.close()
    with fitz.open(target) as check:
        if sum(1 for _ in check[0].widgets())!=len(cells):
            raise RuntimeError('Saved PDF widget count mismatch')
        # Transparent interactive overlays must not alter the rendered figure.
        with fitz.open(source) as original:
            before=original[0].get_pixmap(matrix=fitz.Matrix(.5,.5),annots=False)
            after=check[0].get_pixmap(matrix=fitz.Matrix(.5,.5),annots=True)
            if before.width!=after.width or before.height!=after.height or before.samples!=after.samples:
                raise RuntimeError('Interactive overlays changed the visible source page; inspect the output before use')
    (args.out_dir/f'{name}_residue_hover_records.json').write_text(json.dumps(cells,indent=2)+'\n')
    (args.out_dir/f'{name}_residue_hover_qc.json').write_text(json.dumps({'status':'complete','source_files':[{'path':str(f),'sha256':hashlib.sha256(f.read_bytes()).hexdigest()} for f in sources],
        'cells':len(cells),'source_page_visual_check':'pixel-identical at 0.5x with widgets enabled',
        'third_selection':'maximum mean pair percentage; ties: pair shared counts, triple count, ID',
        'viewer_note':'Tooltips depend on PDF viewer. Use a desktop viewer supporting form-field tooltips; positive cells also link to full residue pages.',
        'output':str(target)},indent=2)+'\n')
    print('Open in Adobe Acrobat Reader: '+str(target))

if __name__=='__main__':
    main()
