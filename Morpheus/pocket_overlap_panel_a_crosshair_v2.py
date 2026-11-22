"""AK2 four-panel explorer: in-panel residue rows, no links or appendix pages.
Builds HTML crosshairs and a one-page Acrobat-JavaScript PDF. Run explicitly.
Common ordering is preserved by default; panelwise compaction is opt-in.
"""
import argparse
import base64
import csv
import hashlib
import io
import itertools
import json
import math
import sys
from pathlib import Path
from types import SimpleNamespace
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pymupdf as fitz
from PIL import Image
from Bio import SeqIO
from csv_heatmap_ordered import draw_heatmap, colormap
from pocket_overlap_interactive import EVAN, METHODS, PAIRS, table
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'Intersection_graphs'))
from three_method_overlap_order_v3 import assignment


def pct(a,b):
    return 100*len(a&b)/min(len(a),len(b))


def compact(panel,residues):
    """Independent matching: maximize >=50 edges, then >0 edges, %, counts."""
    rows,cols=panel['rows'],panel['columns'];n=max(len(rows),len(cols))
    if not rows or not cols:
        return
    bound=1+sum(len(residues[a]&residues[b]) for a in rows for b in cols)
    percent_bound=n*100*10**10+1
    cardinal_bound=n+1
    scores=[]
    for i in range(n):
        row=[]
        for j in range(n):
            if i>=len(rows) or j>=len(cols):
                row.append(0);continue
            v=panel['percentage'][i][j];count=int(panel['counts'][i][j])
            if v is None:
                row.append(0);continue
            score=(((int(v>=50)*cardinal_bound+int(v>0))*percent_bound+round(v*10**10))*bound+count)
            row.append(-score)
        scores.append(row)
    match=assignment(scores)
    selected=[(match[j],j) for j in range(n) if match[j]<len(rows) and j<len(cols)
              and panel['percentage'][match[j]][j] is not None and panel['percentage'][match[j]][j]>0]
    selected.sort(key=lambda ij:(-panel['percentage'][ij[0]][ij[1]],-panel['counts'][ij[0]][ij[1]],rows[ij[0]],cols[ij[1]]))
    ri=[i for i,j in selected];ci=[j for i,j in selected]
    def support(index,axis):
        vals=[panel['percentage'][index][j] for j in range(len(cols))] if axis==0 else [panel['percentage'][i][index] for i in range(len(rows))]
        return max((v for v in vals if v is not None),default=-1)
    ri+=sorted((i for i in range(len(rows)) if i not in ri),key=lambda i:(-support(i,0),rows[i]))
    ci+=sorted((j for j in range(len(cols)) if j not in ci),key=lambda j:(-support(j,1),cols[j]))
    for metric in ('percentage','counts'):
        old=panel[metric];panel[metric]=[[old[i][j] for j in ci] for i in ri]
    panel['rows']=[rows[i] for i in ri];panel['columns']=[cols[j] for j in ci]


def load(args):
    protein=args.protein;folder=args.ordered_root/protein;sources=[]
    def src(path):
        sources.append({'path':str(path),'sha256':hashlib.sha256(path.read_bytes()).hexdigest()});return path
    qc=json.loads(src(folder/f'{protein}_overlap_order_qc.json').read_text())
    if qc.get('status')!='complete':raise ValueError('Incomplete ordering QC')
    rs={}
    with src(args.residue_root/protein/f'{protein}_complete_pocket_residues.tsv').open(newline='') as f:
        for r in csv.DictReader(f,delimiter='\t'):
            positions=set(map(int,filter(None,r['residues'].split(','))))
            if r['pocket_id'] in rs or len(positions)!=int(r['residue_count']):raise ValueError('Invalid residues')
            rs[r['pocket_id']]=positions
    sequence=str(SeqIO.read(src(args.genbank_root/f'{protein}.gb'),'genbank').seq)
    for ids in qc['orders'].values():
        for id in ids:
            if not rs[id] or min(rs[id])<1 or max(rs[id])>len(sequence):raise ValueError('Invalid sequence positions')
    panels=[]
    for letter,(a,b) in zip('BCD',PAIRS):
        path=src(folder/f'{protein}_{a}_{b}_ordered_percentage.csv')
        countpath=src(folder/f'{protein}_{a}_{b}_ordered_counts.csv')
        rows,cols,values=table(path);cr,cc,counts=table(countpath)
        if rows!=qc['orders'][a] or cols!=qc['orders'][b] or cr!=rows or cc!=cols:raise ValueError('Inconsistent axes')
        for i,left in enumerate(rows):
            for j,right in enumerate(cols):
                if values[i][j] is None or counts[i][j] is None:raise ValueError('Missing cell: this prototype requires complete values')
                if counts[i][j]!=len(rs[left]&rs[right]) or not math.isclose(values[i][j],pct(rs[left],rs[right]),abs_tol=1e-8):raise ValueError('Residue/matrix mismatch')
        panel={'letter':letter,'methods':[a,b],'rows':rows,'columns':cols,'percentage':values,'counts':counts}
        if args.ordering=='panelwise':compact(panel,rs)
        panels.append(panel)
    renderqc=src(args.figure_root/protein/f'{protein}_structure_and_pairwise_pocket_overlap_comparisons_ordered_percentage_composite_qc.json')
    rq=json.loads(renderqc.read_text())
    image=Image.open(src(Path(rq['structure_source']))).convert('RGB')
    if rq['structure_crop_pixels']:image=image.crop(rq['structure_crop_pixels'])
    image.thumbnail((1200,800));buf=io.BytesIO();image.save(buf,format='PNG')
    cells=[]
    def labels(s):return ', '.join(sequence[n-1]+str(n) for n in sorted(s)) or 'none'
    for p in panels:
        a,b=p['methods'];thirdmethod=next(m for m in METHODS if m not in (a,b))
        for i,left in enumerate(p['rows']):
            for j,right in enumerate(p['columns']):
                options=qc['orders'][thirdmethod]
                c=min(options,key=lambda c:(-round((pct(rs[left],rs[c])+pct(rs[right],rs[c]))/2,10),-(len(rs[left]&rs[c])+len(rs[right]&rs[c])),-len(rs[left]&rs[right]&rs[c]),c)) if options else None
                ids={a:left,b:right,thirdmethod:c}
                shared=rs[left]&rs[right]
                # Brackets are the same common set on all three lines when a third pocket exists.
                common=shared&rs[c] if c else shared
                lines=[]
                for method in ('FPocket','DoGSite','AutoSite'):
                    id=ids[method]
                    lines.append(f'{method} {id}: ({labels(common)}) - {labels(rs[id]-common)}' if id else f'{method}: no pocket available')
                summary=f'{left} x {right}: {p["percentage"][i][j]:.5g}%; pair intersection ({len(shared)}): {labels(shared)}. '
                if c:
                    summary+=f'Best third: {c}; overlaps to first/second {pct(rs[left],rs[c]):.5g}% / {pct(rs[right],rs[c]):.5g}%. Three-way common: {len(common)}.'
                else:summary+='No third method; brackets show pairwise common residues.'
                cells.append({'panel':p['letter'],'i':i,'j':j,'ids':ids,'lines':lines,'summary':summary})
    data={'protein':protein,'ordering':args.ordering,'panels':panels,'cells':cells,'image':'data:image/png;base64,'+base64.b64encode(buf.getvalue()).decode()}
    return data,image,sources


def pdf(data,image,path):
    args=SimpleNamespace(color_config=None,count_vmax=None,no_annotate=False,xlabel=None,ylabel=None)
    fig=plt.figure(figsize=(18,14),dpi=100,layout='constrained')
    gs=fig.add_gridspec(2,2)
    ag=gs[0,0].subgridspec(2,1,height_ratios=[2,1.35])
    ai=fig.add_subplot(ag[0]);ai.imshow(image);ai.axis('off');ai.set_title('A   Protein structure and selected pocket residues')
    info=fig.add_subplot(ag[1]);info.axis('off')
    axes={}
    for panel,slot in zip(data['panels'],[gs[0,1],gs[1,0],gs[1,1]]):
        ax=fig.add_subplot(slot);axes[panel['letter']]=ax
        draw_heatmap(fig,ax,panel['rows'],panel['columns'],np.array(panel['percentage']), 'percentage',args,panel['letter']+'   '+' - '.join(panel['methods']),composite=True)
    fig.suptitle(data['protein']+' pocket overlaps - '+('independent compact panel orders' if data['ordering']=='panelwise' else 'common method orders'),fontsize=17)
    fig.canvas.draw();fig.set_layout_engine(None)
    # Save at fixed page size: no tight cropping, so data -> PDF coordinates remain exact.
    memory=io.BytesIO();fig.savefig(memory,format='pdf',dpi=130)
    pageheight=14*72
    def rect_from_display(x0,y0,x1,y1):
        return fitz.Rect(min(x0,x1)/fig.dpi*72,pageheight-max(y0,y1)/fig.dpi*72,max(x0,x1)/fig.dpi*72,pageheight-min(y0,y1)/fig.dpi*72)
    boxes={}
    for cell in data['cells']:
        ax=axes[cell['panel']];(x0,y0),(x1,y1)=ax.transData.transform([(cell['j'],cell['i']),(cell['j']+1,cell['i']+1)])
        boxes[(cell['panel'],cell['i'],cell['j'])]=rect_from_display(x0,y0,x1,y1)
    pos=info.get_window_extent();area=rect_from_display(pos.x0,pos.y0,pos.x1,pos.y1);plt.close(fig)
    doc=fitz.open(stream=memory.getvalue(),filetype='pdf');page=doc[0]
    def field(name,rect,value='',button=False):
        w=fitz.Widget();w.field_name=name;w.rect=rect;w.border_width=0;w.border_color=None;w.fill_color=None
        if button:
            w.field_type=fitz.PDF_WIDGET_TYPE_BUTTON;w.field_flags=fitz.PDF_BTN_FIELD_IS_PUSHBUTTON;w.button_caption='';w.text_font='Helv';w.text_fontsize=7
        else:
            w.field_type=fitz.PDF_WIDGET_TYPE_TEXT;w.field_flags=fitz.PDF_FIELD_IS_READ_ONLY|fitz.PDF_TX_FIELD_IS_MULTILINE;w.field_value=value;w.text_fontsize=0;w.text_color=[.05,.1,.15]
        return page.add_widget(w)
    names=['FPocket','DoGSite','AutoSite','selection']
    for k,name in enumerate(names):
        r=fitz.Rect(area.x0,area.y0+k*area.height/4,area.x1,area.y0+(k+1)*area.height/4-3)
        field('res_'+name,r,name+': hover over a cell in Acrobat Reader (JavaScript required)' if k<3 else 'Brackets: common to all three selected pockets; after the bracket: remaining residues.')
    widgets={};allnames=[]
    for cell in data['cells']:
        name=f'cell_{cell["panel"]}_{cell["i"]}_{cell["j"]}';allnames.append(name)
        w=field(name,boxes[(cell['panel'],cell['i'],cell['j'])],button=True);widgets[name]=w.xref
    # PDF form fields do not provide a portable alpha fill. Pre-blend each base
    # cell color with neutral gray and redraw its value as the button caption.
    # This preserves the value instead of hiding it under an opaque gray layer.
    cmap=colormap(None)
    reset_js='var reset='+json.dumps(allnames)+';var f;'
    reset_js+='for(var k=0;k<reset.length;k++){f=this.getField(reset[k]);f.fillColor=["T"];f.strokeColor=["T"];f.lineWidth=0;f.buttonSetCaption("");}'
    exit_action=doc.get_new_xref();doc.update_object(exit_action,'<</S/JavaScript>>')
    doc.xref_set_key(exit_action,'JS',fitz.get_pdf_str(reset_js))
    for cell in data['cells']:
        name=f'cell_{cell["panel"]}_{cell["i"]}_{cell["j"]}'
        marked=[]
        for other in data['cells']:
            p=next(p for p in data['panels'] if p['letter']==other['panel'])
            a,b=p['methods']
            source=next(p for p in data['panels'] if p['letter']==cell['panel'])
            # Only the two axes physically under the pointer propagate to peers.
            # The inferred third pocket still appears in panel A, not in the crosshair.
            hovered_ids={m:cell['ids'][m] for m in source['methods']}
            if p['rows'][other['i']]==hovered_ids.get(a) or p['columns'][other['j']]==hovered_ids.get(b):
                v=p['percentage'][other['i']][other['j']]
                base=cmap(v/100)[:3]
                # Apply the tint once even at the row-column intersection.
                fill=[round(.78*x+.22*.65,6) for x in base]
                luminance=sum(x*y for x,y in zip(fill,(.2126,.7152,.0722)))
                marked.append({'name':f'cell_{other["panel"]}_{other["i"]}_{other["j"]}',
                               'fill':['RGB',*fill],'label':str(math.ceil(round(v,10))),
                               'text':['G',0 if luminance>.45 else 1]})
        js=reset_js+'var mark='+json.dumps(marked)+';'
        js+='for(var k=0;k<mark.length;k++){f=this.getField(mark[k].name);f.fillColor=mark[k].fill;f.textColor=mark[k].text;f.textSize=7;f.buttonSetCaption(mark[k].label);}'
        js+='f=this.getField('+json.dumps(name)+');f.strokeColor=["G",0.65];f.lineWidth=1;'
        for method,line in zip(names[:3],cell['lines']):js+='this.getField('+json.dumps('res_'+method)+').value='+json.dumps(line)+';'
        js+='this.getField("res_selection").value='+json.dumps(cell['summary'])+';'
        action=doc.get_new_xref();doc.update_object(action,'<</S/JavaScript>>');doc.xref_set_key(action,'JS',fitz.get_pdf_str(js))
        doc.xref_set_key(widgets[name],'AA',f'<</E {action} 0 R /U {action} 0 R /X {exit_action} 0 R>>')
    doc.save(path,garbage=4,deflate=True);doc.close()
    with fitz.open(path) as check:
        if len(check)!=1 or sum(1 for _ in check[0].widgets())!=len(data['cells'])+4:raise RuntimeError('PDF validation failed')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--protein',default='AK2')
    p.add_argument('--ordering',choices=('common','panelwise'),default='common')
    p.add_argument('--ordered-root',type=Path,default=EVAN/'Pocket_Overlap_Ordered_v3_WSL_all_fullresidues_min50_20261021_144447')
    p.add_argument('--figure-root',type=Path,default=EVAN/'Figures/Pocket_Overlap_Morpheus_v3_WSL_all_fullresidues_min50_20261021_144447')
    p.add_argument('--residue-root',type=Path,default=EVAN/'Pocket_Overlap_Complete_v2_WSL_all_20261013_141015/QC')
    p.add_argument('--genbank-root',type=Path,default=EVAN/'Genebank_Annotations/merge_AFB_Fpock_DGSite_ASpock_45nm/Fpockt')
    p.add_argument('--out-dir',required=True,type=Path)
    args=p.parse_args()
    if not args.protein.isalnum():p.error('Invalid protein identifier')
    if args.out_dir.exists():p.error('Choose a new output folder')
    template=Path(__file__).with_name('pocket_overlap_panel_a_crosshair_v2_template.html').read_text(encoding='utf-8')
    data,image,sources=load(args)
    args.out_dir.mkdir(parents=True)
    payload=base64.b64encode(json.dumps(data,ensure_ascii=True,allow_nan=False).encode()).decode()
    (args.out_dir/f'{args.protein}_four_panel_residues.html').write_text(template.replace('__PAYLOAD_BASE64__',payload),encoding='utf-8')
    pdf(data,image,args.out_dir/f'{args.protein}_four_panel_residues_acrobat.pdf')
    with (args.out_dir/f'{args.protein}_display_orders.tsv').open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(['panel','method','axis','position','pocket'])
        for panel in data['panels']:
            for method,axis in zip(panel['methods'],('rows','columns')):
                w.writerows((panel['letter'],method,axis,i,id) for i,id in enumerate(panel[axis],1))
    report={'status':'complete','ordering':args.ordering,'sources':sources,'links':0,'pdf_pages':1,'crosshair':'source-panel row and column; peer panels only the shared hovered-pocket axis; inferred third pocket excluded from crosshair',
            'html_color_policy':'percentage-derived colors in both display modes; only numeric labels change','html_layout':'viewport-fit 2x2 grid; fixed residue tracks with scrollbars; legend above panels',
            'common_brackets':'intersection of all three selected pockets; pairwise intersection shown separately',
            'third_selection':'max mean percentage to hovered pair, then pair shared counts, triple count, ID',
            'note':'Panelwise ordering is independent and changes per-panel method axes; common retains existing axes. PDF mouse actions require compatible Acrobat JavaScript and remain a viewer-level acceptance test.'}
    (args.out_dir/f'{args.protein}_panel_a_qc.json').write_text(json.dumps(report,indent=2)+'\n')
    print('Created HTML and single-page Acrobat PDF in '+str(args.out_dir))

if __name__=='__main__':main()
