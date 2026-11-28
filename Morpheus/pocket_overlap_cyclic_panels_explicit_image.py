"""Cyclic four-panel explorer with residues below each heatmap.
A structure; B AutoSite rows/FPocket columns; C FPocket rows/DoGSite columns;
D DoGSite rows/AutoSite columns (transpose). Existing common orders are preserved.
Creates self-contained HTML plus one-page Acrobat-JavaScript PDF on explicit run.
"""
import argparse
import hashlib
from pocket_overlap_structure_3d import embed_structure, DEFAULT_NGL
import base64
import csv
import io
import json
import math
from pathlib import Path
from types import SimpleNamespace
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pymupdf as fitz
from Bio import SeqIO
from PIL import Image
from csv_heatmap_ordered import draw_heatmap, colormap
from pocket_overlap_explicit_image_loader import load as validated_load
from pocket_overlap_interactive import EVAN, METHODS

DISPLAY = [('B','AutoSite','FPocket'),('C','FPocket','DoGSite'),('D','DoGSite','AutoSite')]
SHORT = {'AutoSite':'AS','FPocket':'FP','DoGSite':'DG'}

def trim_white(image,threshold=246,margin_fraction=.015):
    """Trim blank borders only; preserve every detected foreground pixel and aspect."""
    image=image.convert('RGB');pixels=np.asarray(image)
    mask=np.any(pixels<threshold,axis=2)
    ys,xs=np.where(mask)
    if not len(xs):return image,{'box':[0,0,image.width,image.height],'blank':True}
    padding=max(3,round(max(xs.max()-xs.min()+1,ys.max()-ys.min()+1)*margin_fraction))
    box=[max(0,int(xs.min())-padding),max(0,int(ys.min())-padding),
         min(image.width,int(xs.max())+1+padding),min(image.height,int(ys.max())+1+padding)]
    return image.crop(box),{'box':box,'input_size':list(image.size),'threshold':threshold,
                           'padding_pixels':padding,'blank':False}

def overlap(a,b):
    return 100*len(a&b)/min(len(a),len(b))


def cyclic_panels(panels):
    result=[]
    for letter,a,b in DISPLAY:
        source=next(p for p in panels if set(p['methods'])=={a,b})
        transpose=source['methods']!=[a,b]
        p={'letter':letter,'methods':[a,b],
           'rows':list(source['columns'] if transpose else source['rows']),
           'columns':list(source['rows'] if transpose else source['columns']),
           'source_panel':source['letter'],'transposed':transpose}
        for key in ('percentage','counts'):
            p[key]=[[source[key][j][i] for j in range(len(source['rows']))]
                     for i in range(len(source['columns']))] if transpose else [list(r) for r in source[key]]
            # Validate by pocket IDs, independently of axis direction.
            old={(source['rows'][i],source['columns'][j]):v
                 for i,row in enumerate(source[key]) for j,v in enumerate(row)}
            for i,left in enumerate(p['rows']):
                for j,right in enumerate(p['columns']):
                    pair=(right,left) if transpose else (left,right)
                    if p[key][i][j]!=old[pair]:raise ValueError('Transpose changed pocket-keyed values')
        result.append(p)
    for method in METHODS:
        vertical=[p['rows'] for p in result if p['methods'][0]==method]
        horizontal=[p['columns'] for p in result if p['methods'][1]==method]
        if len(vertical)!=1 or len(horizontal)!=1 or vertical[0]!=horizontal[0]:
            raise ValueError('Each method must appear once per axis with identical pocket order')
    return result


def labels(positions,sequence):
    return ', '.join(sequence[n-1]+str(n) for n in sorted(positions)) or 'none'


def selection(p,i,j,panels,orders,rs,sequence):
    a,b=p['methods'];left=p['rows'][i];right=p['columns'][j]
    third_method=next(m for m in METHODS if m not in (a,b))
    candidates=orders[third_method]
    third=min(candidates,key=lambda c:(-round((overlap(rs[left],rs[c])+overlap(rs[right],rs[c]))/2,10),
          -(len(rs[left]&rs[c])+len(rs[right]&rs[c])),-len(rs[left]&rs[right]&rs[c]),c)) if candidates else None
    ids={a:left,b:right,third_method:third}
    pair_common=rs[left]&rs[right]
    triple=pair_common&rs[third] if third else set()
    if third:
        lscore=overlap(rs[left],rs[third]);rscore=overlap(rs[right],rs[third]);mean=(lscore+rscore)/2
        support=f'Best third candidate: {third_method} {third}; mean pair overlap {mean:.5g}% = ({lscore:.5g}% + {rscore:.5g}%)/2. '
        support+=f'Three-way intersection ({len(triple)}): {labels(triple,sequence)}. '
        support+='This maximizes mean pair overlap, not triple-intersection size.'
        if mean==0:support+=' No overlap supports the third candidate.'
    else:
        mean=None;support='No retained third-method pocket. No three-way intersection is asserted.'
    footers={}
    for target in panels:
        methods=target['methods'];u=ids[methods[0]];v=ids[methods[1]]
        common=rs[u]&rs[v] if u and v else set()
        lines=[]
        for method,id in zip(methods,(u,v)):
            suffix='*' if method==third_method and id else ''
            lines.append(f'{SHORT[method]} {id}{suffix}: ({labels(common,sequence)}) - {labels(rs[id]-common,sequence)}'
                         if id else f'{method}: no retained pocket')
        local=f'{u} / {v}: {overlap(rs[u],rs[v]):.5g}%; pair intersection {len(common)}. ' if u and v else 'Pair unavailable. '
        if target['letter']==p['letter']:
            local='Hovered pair. '+local+support
        else:
            local='Context using the inferred third candidate; not a second hovered cell. '+local+f'Three-way common: {len(triple)}.'
        badge=f'{overlap(rs[u],rs[v]):.0f}% | n={len(common)} | 3-way={len(triple)}' if u and v else 'Pair unavailable'
        footers[target['letter']]={'lines':lines,'summary':local,'badge':badge}
    return {'panel':p['letter'],'i':i,'j':j,'ids':ids,'hovered_methods':list(p['methods']),
            'third_method':third_method,'third_pocket':third,'third_mean_percentage':mean,
            'pair_common':sorted(pair_common),'triple_common':sorted(triple),'footers':footers}


def load(args):
    data,image,sources=validated_load(args)
    with Image.open(args.structure_image) as original:
        image=original.convert('RGB')
    image,data['structure_trim']=trim_white(image)
    buffer=io.BytesIO();image.save(buffer,format='PNG')
    data['image']='data:image/png;base64,'+base64.b64encode(buffer.getvalue()).decode()
    data['panels']=cyclic_panels(data['panels'])
    folder=args.ordered_root/args.protein
    orders=json.loads((folder/f'{args.protein}_overlap_order_qc.json').read_text())['orders']
    rs={}
    with (args.residue_root/args.protein/f'{args.protein}_complete_pocket_residues.tsv').open(newline='') as f:
        for row in csv.DictReader(f,delimiter='\t'):rs[row['pocket_id']]=set(map(int,filter(None,row['residues'].split(','))))
    sequence=str(SeqIO.read(args.genbank_root/f'{args.protein}.gb','genbank').seq)
    data['cells']=[selection(p,i,j,data['panels'],orders,rs,sequence)
                   for p in data['panels'] for i in range(len(p['rows'])) for j in range(len(p['columns']))]
    return data,image,sources


def pdf(data,image,path):
    options=SimpleNamespace(color_config=None,count_vmax=None,no_annotate=False,xlabel=None,ylabel=None)
    fig=plt.figure(figsize=(18,14),dpi=100,layout='constrained');gs=fig.add_gridspec(2,2)
    structure=fig.add_subplot(gs[0,0]);structure.imshow(image);structure.axis('off')
    structure.set_title('A   Filtered protein structural model',fontweight='bold')
    axes={};infos={};headers={}
    for panel,slot in zip(data['panels'],[gs[0,1],gs[1,0],gs[1,1]]):
        sub=slot.subgridspec(3,1,height_ratios=[.34,8,.65],hspace=.01)
        head=fig.add_subplot(sub[0]);head.axis('off')
        head.text(0,.5,panel['letter']+'   '+' - '.join(panel['methods']),ha='left',va='center',fontsize=11,fontweight='bold')
        ax=fig.add_subplot(sub[1]);info=fig.add_subplot(sub[2]);info.axis('off')
        axes[panel['letter']]=ax;infos[panel['letter']]=info;headers[panel['letter']]=head
        draw_heatmap(fig,ax,panel['rows'],panel['columns'],np.array(panel['percentage']), 'percentage',options,'',composite=True)
    fig.suptitle(data['protein']+' pocket overlaps - cyclic axes, common pocket orders',fontsize=17)
    fig.canvas.draw();fig.set_layout_engine(None);memory=io.BytesIO();fig.savefig(memory,format='pdf',dpi=130)
    def rect(x0,y0,x1,y1):return fitz.Rect(min(x0,x1)*72/fig.dpi,14*72-max(y0,y1)*72/fig.dpi,max(x0,x1)*72/fig.dpi,14*72-min(y0,y1)*72/fig.dpi)
    boxes={}
    for cell in data['cells']:
        pts=axes[cell['panel']].transData.transform([(cell['j'],cell['i']),(cell['j']+1,cell['i']+1)])
        boxes[(cell['panel'],cell['i'],cell['j'])]=rect(*pts[0],*pts[1])
    areas={}
    for letter,info in infos.items():
        b=info.get_window_extent();areas[letter]=rect(b.x0,b.y0,b.x1,b.y1)
    head_areas={}
    for letter,head in headers.items():
        b=head.get_window_extent();head_areas[letter]=rect(b.x0+.47*b.width,b.y0,b.x1,b.y1)
    plt.close(fig);doc=fitz.open(stream=memory.getvalue(),filetype='pdf');page=doc[0]
    def field(name,r,value='',button=False):
        w=fitz.Widget();w.field_name=name;w.rect=r;w.border_width=0;w.border_color=None;w.fill_color=None
        if button:
            w.field_type=fitz.PDF_WIDGET_TYPE_BUTTON;w.field_flags=fitz.PDF_BTN_FIELD_IS_PUSHBUTTON;w.button_caption='';w.text_font='Helv';w.text_fontsize=7
        else:
            w.field_type=fitz.PDF_WIDGET_TYPE_TEXT;w.field_flags=fitz.PDF_FIELD_IS_READ_ONLY|fitz.PDF_TX_FIELD_IS_MULTILINE;w.field_value=value;w.text_fontsize=0;w.text_color=[.05,.1,.15]
        return page.add_widget(w)
    for panel in data['panels']:
        letter=panel['letter'];area=areas[letter]
        for k in range(2):
            r=fitz.Rect(area.x0,area.y0+k*area.height/2,area.x1,area.y0+(k+1)*area.height/2-1)
            field('res_'+letter+'_'+str(k),r,panel['methods'][k]+': hover a cell in Acrobat Reader')
        field('res_'+letter+'_2',head_areas[letter],'Hover: % | shared n | 3-way n')
    widgets={};allnames=[]
    for cell in data['cells']:
        name=f'cell_{cell["panel"]}_{cell["i"]}_{cell["j"]}';allnames.append(name)
        widgets[name]=field(name,boxes[(cell['panel'],cell['i'],cell['j'])],button=True).xref
    cmap=colormap(None)
    reset='var reset='+json.dumps(allnames)+';var f;for(var k=0;k<reset.length;k++){f=this.getField(reset[k]);f.fillColor=["T"];f.strokeColor=["T"];f.lineWidth=0;f.buttonSetCaption("");}'
    exit_action=doc.get_new_xref();doc.update_object(exit_action,'<</S/JavaScript>>');doc.xref_set_key(exit_action,'JS',fitz.get_pdf_str(reset))
    for cell in data['cells']:
        marked=[];hover={m:cell['ids'][m] for m in cell['hovered_methods']}
        for other in data['cells']:
            panel=next(p for p in data['panels'] if p['letter']==other['panel']);a,b=panel['methods']
            if panel['rows'][other['i']]!=hover.get(a) and panel['columns'][other['j']]!=hover.get(b):continue
            value=panel['percentage'][other['i']][other['j']];rgb=[round(.78*v+.22*.65,6) for v in cmap(value/100)[:3]]
            luminance=sum(v*w for v,w in zip(rgb,(.2126,.7152,.0722)))
            marked.append({'name':f'cell_{other["panel"]}_{other["i"]}_{other["j"]}','fill':['RGB',*rgb],
                           'label':str(math.ceil(round(value,10))),'text':['G',0 if luminance>.45 else 1]})
        js=reset+'var mark='+json.dumps(marked)+';for(var k=0;k<mark.length;k++){f=this.getField(mark[k].name);f.fillColor=mark[k].fill;f.textColor=mark[k].text;f.textSize=7;f.buttonSetCaption(mark[k].label);}'
        for letter,footer in cell['footers'].items():
            for k,text in enumerate(footer['lines']+[footer['badge']]):
                js+='this.getField('+json.dumps('res_'+letter+'_'+str(k))+').value='+json.dumps(text)+';'
            js+='this.getField('+json.dumps('res_'+letter+'_2')+').userName='+json.dumps(footer['summary'])+';'
        action=doc.get_new_xref();doc.update_object(action,'<</S/JavaScript>>');doc.xref_set_key(action,'JS',fitz.get_pdf_str(js))
        name=f'cell_{cell["panel"]}_{cell["i"]}_{cell["j"]}'
        doc.xref_set_key(widgets[name],'AA',f'<</E {action} 0 R /U {action} 0 R /X {exit_action} 0 R>>')
    doc.save(path,garbage=4,deflate=True);doc.close()
    with fitz.open(path) as check:
        if len(check)!=1 or sum(1 for _ in check[0].widgets())!=len(data['cells'])+9:raise RuntimeError('PDF structure validation failed')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--protein',default='AK2');p.add_argument('--ordering',choices=('common',),default='common')
    p.add_argument('--ordered-root',type=Path,default=EVAN/'Pocket_Overlap_Ordered_v3_WSL_all_fullresidues_min50_20261021_144447')
    p.add_argument('--structure-image',required=True,type=Path,help='Standalone protein image; no composite cropping')
    p.add_argument('--structure-pdb',type=Path,help='Optional AlphaFold PDB: embed interactive offline 3D in HTML panel A; PDF still uses PNG')
    p.add_argument('--ngl-js',type=Path,default=DEFAULT_NGL,help='Pinned local NGL bundle for offline 3D')
    p.add_argument('--html-only',action='store_true',help='Skip Acrobat PDF generation')
    p.add_argument('--residue-root',type=Path,default=EVAN/'Pocket_Overlap_Complete_v2_WSL_all_20261013_141015/QC')
    p.add_argument('--genbank-root',type=Path,default=EVAN/'Genebank_Annotations/merge_AFB_Fpock_DGSite_ASpock_45nm/Fpockt')
    p.add_argument('--out-dir',required=True,type=Path);args=p.parse_args()
    if not args.protein.isalnum():p.error('Invalid protein identifier')
    if args.out_dir.exists():p.error('Choose a new output directory')
    if args.structure_pdb:
        for file in (args.structure_pdb,args.ngl_js):
            if not file.is_file():p.error('Missing 3D input: '+str(file))
    template=Path(__file__).with_name('pocket_overlap_cyclic_panels_compact_v2_template.html').read_text(encoding='utf-8')
    data,image,sources=load(args)
    payload=base64.b64encode(json.dumps(data,ensure_ascii=True,allow_nan=False).encode()).decode()
    html=template.replace('__PAYLOAD_BASE64__',payload)
    if args.structure_pdb:
        html=embed_structure(html,args.protein,args.structure_pdb,args.ngl_js)
        for file in (args.structure_pdb,args.ngl_js):
            sources.append({'path':str(file),'sha256':hashlib.sha256(file.read_bytes()).hexdigest()})
    args.out_dir.mkdir(parents=True)
    (args.out_dir/f'{args.protein}_cyclic_panels_residues.html').write_text(html,encoding='utf-8')
    if not args.html_only:
        pdf(data,image,args.out_dir/f'{args.protein}_cyclic_panels_residues_acrobat.pdf')
    with (args.out_dir/f'{args.protein}_cyclic_display_orders.tsv').open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(['panel','method','axis','position','pocket'])
        for panel in data['panels']:
            for method,axis in zip(panel['methods'],('rows','columns')):w.writerows((panel['letter'],method,axis,i,id) for i,id in enumerate(panel[axis],1))
    qc={'status':'complete','sources':sources,'ordering':'unchanged common V3 per-method pocket orders',
        'display_layout':[{'panel':p['letter'],'vertical':p['methods'][0],'horizontal':p['methods'][1],'transposed':p['transposed'],'source_panel':p['source_panel']} for p in data['panels']],
        'third_rule':'maximum mean pair percentage; ties: summed shared counts, triple count, ID; NOT maximum triple intersection',
        'brackets':'local pair intersection of the two pockets listed below each heatmap; remaining residues follow',
        'crosshair':'only the two directly hovered pocket axes propagate; inferred third is excluded',
        'structure_trim':data['structure_trim'],'layout':'tight structure crop; fixed-height residue rows with space for two visible text lines per pocket and scrollbars beyond; selection badge beside each panel title',
        'pdf_pages':0 if args.html_only else 1,'viewer_acceptance':'Acrobat JavaScript mouse actions require user testing; HTML has no external dependencies'}
    qc['html_panel_a']='interactive_3d' if args.structure_pdb else 'static_image'
    qc['structure_pdb']=str(args.structure_pdb) if args.structure_pdb else None
    qc['structure_coloring']='AlphaFold pLDDT from B-factor' if args.structure_pdb else None
    qc['html_offline']=True
    if args.structure_pdb:
        qc['layout']='interactive 3D structure in panel A; unchanged cyclic heatmaps and residue rows'
        qc['structure_trim_applies_to']='PNG only; HTML uses the supplied PDB'
    (args.out_dir/f'{args.protein}_cyclic_panels_qc.json').write_text(json.dumps(qc,indent=2)+'\n')
    print('Created HTML'+('' if args.html_only else ' and PDF')+' in '+str(args.out_dir))

if __name__=='__main__':main()
