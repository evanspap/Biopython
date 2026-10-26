"""Export a self-contained interactive pocket-overlap HTML; never modifies PDFs.
Uses existing ordered matrices, full residue sets and the merged GenBank sequence.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from Bio import SeqIO

EVAN = Path('/mnt/c/Partners HealthCare Dropbox/Evangelos Papadopoulos/MMSEGs Discussion/GeneDeepDives/Evangelos')
PAIRS = [('AutoSite','DoGSite'), ('FPocket','DoGSite'), ('AutoSite','FPocket')]
METHODS = ['AutoSite','FPocket','DoGSite']


def table(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        rows=list(csv.reader(f))
    columns=rows[0][1:]
    labels=[r[0] for r in rows[1:]]
    if len(set(columns))!=len(columns) or len(set(labels))!=len(labels):
        raise ValueError(f'Duplicate labels: {path}')
    values=[]
    for row in rows[1:]:
        if len(row)!=len(columns)+1:
            raise ValueError(f'Invalid row length: {path}')
        values.append([None if not v.strip() else float(v) for v in row[1:]])
    return labels, columns, values


HTML = r'''<!doctype html><html lang="en"><meta charset="utf-8">
<title>Pocket overlap explorer</title>
<style>
body{font:15px system-ui;margin:20px;color:#17212d;background:#f5f7fa}h1{margin-bottom:6px}
.controls{margin:15px 0}button,select{padding:7px;margin-right:10px}
.layout{display:grid;grid-template-columns:minmax(600px,1fr) 410px;gap:20px}
section,aside{background:white;padding:16px;border-radius:8px;border:1px solid #ccd4df}
aside{position:sticky;top:10px;max-height:92vh;overflow:auto;align-self:start}
.plot{overflow:auto;margin-bottom:20px}canvas{display:block;cursor:crosshair}
.res{overflow-wrap:anywhere;line-height:1.6;font-family:monospace;font-size:13px}
.note{color:#465466;font-size:13px}h3{margin-bottom:5px}.badge{color:#174c87;font-weight:bold}
@media(max-width:1000px){.layout{display:block}aside{position:static}}
</style>
<h1 id="heading"></h1>
<p class="note">Exact existing pocket order. Hover to inspect; click a cell to pin its residues. Press Escape or Clear pin to unlock.
Crosshairs also highlight the same pockets in the other comparisons.</p>
<div class="controls"><label>Display <select id="mode"><option value="percentage">Overlap percentage</option><option value="counts">Shared-residue count</option></select></label><button id="clear">Clear pin</button><span id="state"></span></div>
<div class="layout"><main id="plots"></main><aside id="details">Hover over a heatmap cell.</aside></div>
<p class="note">Overlap = 100 × |A ∩ B| / min(|A|, |B|). A 100% value means containment, not necessarily identical pockets.
A diagonal position is an ordering correspondence, not proof of three-method agreement. Triple intersections are computed directly from residue sets.
Off-diagonal cells show only their two participating methods. Residues use 1-based GenBank sequence positions.</p>
<script id="payload" type="application/json">__DATA__</script>
<script>
'use strict';
const D=JSON.parse(document.getElementById('payload').textContent);
document.title=D.protein+' pocket overlap explorer';document.getElementById('heading').textContent=document.title;
let active=null,pinned=false;const views=[],cell=27,left=125,top=125;
const mode=()=>document.getElementById('mode').value;
function color(v,max){if(v===null)return '#bfbfbf';let x=max?v/max:0;if(x<.5)return '#000';
let a,b,t;if(x<.75){a=[0,0,255];b=[255,255,255];t=(x-.5)*4}else{a=[255,255,255];b=[255,0,0];t=(x-.75)*4}
return 'rgb('+a.map((v,i)=>Math.round(v+(b[i]-v)*t)).join(',')+')'}
function paint(view){const {p,c,ctx}=view,k=mode(),v=p[k],max=k==='percentage'?100:Math.max(1,...v.flat().filter(x=>x!==null));
ctx.clearRect(0,0,c.width,c.height);ctx.font='11px system-ui';ctx.fillStyle='#17212d';
p.rows.forEach((x,i)=>{ctx.textAlign='right';ctx.fillText(x,left-8,top+(i+.65)*cell)});
p.columns.forEach((x,j)=>{ctx.save();ctx.translate(left+(j+.6)*cell,top-8);ctx.rotate(-Math.PI/2);ctx.textAlign='left';ctx.fillText(x,0,0);ctx.restore()});
for(let i=0;i<p.rows.length;i++)for(let j=0;j<p.columns.length;j++){const x=left+j*cell,y=top+i*cell,n=v[i][j];ctx.fillStyle=color(n,max);ctx.fillRect(x,y,cell,cell);ctx.strokeStyle='#333';ctx.lineWidth=.3;ctx.strokeRect(x,y,cell,cell);ctx.fillStyle=n!==null&&n/max>.67&&n/max<.9?'#111':'#fff';ctx.textAlign='center';ctx.fillText(n===null?'NA':k==='counts'?n:Math.ceil(Number(n.toFixed(10))),x+cell/2,y+cell*.65)}
if(active){ctx.fillStyle='rgba(255,210,0,.2)';ctx.strokeStyle='#ffb000';ctx.lineWidth=2;
const i=p.rows.indexOf(active.ids[p.methods[0]]),j=p.columns.indexOf(active.ids[p.methods[1]]);
if(i>=0){ctx.fillRect(left,top+i*cell,p.columns.length*cell,cell);ctx.strokeRect(left,top+i*cell,p.columns.length*cell,cell)}
if(j>=0){ctx.fillRect(left+j*cell,top,cell,p.rows.length*cell);ctx.strokeRect(left+j*cell,top,cell,p.rows.length*cell)}
}}
function repaint(){views.forEach(paint);document.getElementById('state').textContent=pinned?'Pinned — click another cell to change selection':''}
const intersect=(a,b)=>a.filter(x=>b.includes(x));
function residueText(ids){return ids.length?ids.map(n=>(D.sequence[n-1]||'?')+n).join(', '):'None'}
function block(title,rs){const h=document.createElement('h3');h.textContent=title+' ('+rs.length+')';const t=document.createElement('div');t.className='res';t.textContent=residueText(rs);return [h,t]}
function inspect(view,i,j){const p=view.p,a=p.rows[i],b=p.columns[j],ids={[p.methods[0]]:a,[p.methods[1]]:b};
const diagonal=i===j;let third=null;if(diagonal){const m=D.methods.find(m=>!p.methods.includes(m));third=D.orders[m][i]||null;if(third)ids[m]=third}
active={ids};const pane=document.getElementById('details');pane.replaceChildren();
const title=document.createElement('h2');title.textContent=a+' × '+b;pane.append(title);
const text=document.createElement('p'),pct=p.percentage[i][j];text.textContent='Overlap: '+(pct===null?'missing':pct.toFixed(4)+'%')+'; shared residues: '+p.counts[i][j]+'. '+(diagonal?'Diagonal position '+(i+1)+'.':'Off-diagonal cell.');pane.append(text);
const ar=D.residues[a],br=D.residues[b],ab=intersect(ar,br);pane.append(...block('Pairwise intersection',ab));
for(const m of p.methods){const id=ids[m];pane.append(...block(m+' — '+id,D.residues[id]))}
if(third){const m=D.methods.find(m=>!p.methods.includes(m)),cr=D.residues[third];
const h=document.createElement('p');h.className='badge';h.textContent='Third method at the same ordered position: '+m+' — '+third;pane.append(h);
pane.append(...block(m+' — '+third,cr),...block('Three-way intersection',intersect(ab,cr)));
for(const id of [a,b]){const common=intersect(D.residues[id],cr),pct=100*common.length/Math.min(D.residues[id].length,cr.length);pane.append(...block(id+' ∩ '+third+'; overlap '+pct.toFixed(4)+'%',common))}
}else if(diagonal){const h=document.createElement('p');h.textContent='No third-method pocket at this position; pairwise information only.';pane.append(h)}
repaint()}
for(const p of D.panels){const section=document.createElement('section'),h=document.createElement('h2');h.textContent=p.methods.join('–');section.append(h);
const note=document.createElement('p');note.className='note';note.textContent='Rows: '+p.methods[0]+'; columns: '+p.methods[1]+'. Percentage colors: black <50%, blue 50%, white 75%, red 100%; gray = missing. Count colors use a separate maximum.';section.append(note);
const div=document.createElement('div');div.className='plot';const c=document.createElement('canvas');c.width=left+p.columns.length*cell+10;c.height=top+p.rows.length*cell+10;div.append(c);section.append(div);document.getElementById('plots').append(section);
const view={p,c,ctx:c.getContext('2d')};views.push(view);
function locate(e){const r=c.getBoundingClientRect(),j=Math.floor(((e.clientX-r.left)*c.width/r.width-left)/cell),i=Math.floor(((e.clientY-r.top)*c.height/r.height-top)/cell);return i>=0&&j>=0&&i<p.rows.length&&j<p.columns.length?[i,j]:null}
c.addEventListener('mousemove',e=>{if(pinned)return;const ij=locate(e);if(ij)inspect(view,...ij)});
c.addEventListener('click',e=>{const ij=locate(e);if(ij){pinned=true;inspect(view,...ij)}});
if(!p.rows.length||!p.columns.length){const n=document.createElement('p');n.textContent='No pockets available for one or both methods.';section.append(n)}
}
function clear(){pinned=false;active=null;document.getElementById('details').textContent='Hover over a heatmap cell.';repaint()}
document.getElementById('clear').onclick=clear;document.addEventListener('keydown',e=>{if(e.key==='Escape')clear()});document.getElementById('mode').onchange=repaint;repaint();
</script></html>'''


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--protein',default='AK2')
    p.add_argument('--ordered-root',type=Path,default=EVAN/'Pocket_Overlap_Ordered_v3_WSL_all_fullresidues_min50_20261021_144447')
    p.add_argument('--residue-root',type=Path,default=EVAN/'Pocket_Overlap_Complete_v2_WSL_all_20261013_141015/QC')
    p.add_argument('--genbank-root',type=Path,default=EVAN/'Genebank_Annotations/merge_AFB_Fpock_DGSite_ASpock_45nm/Fpockt')
    p.add_argument('--out-dir',required=True,type=Path)
    args=p.parse_args()
    if not args.protein.isalnum():
        p.error('Protein must be alphanumeric')
    protein=args.protein
    folder=args.ordered_root/protein
    sources=[]
    def source(path):
        sources.append({'path':str(path),'sha256':hashlib.sha256(path.read_bytes()).hexdigest()})
        return path
    qc=json.loads(source(folder/f'{protein}_overlap_order_qc.json').read_text())
    if qc.get('status')!='complete':
        raise ValueError('Ordering QC is not complete')
    orders=qc['orders']
    residues={}
    with source(args.residue_root/protein/f'{protein}_complete_pocket_residues.tsv').open(encoding='utf-8-sig',newline='') as f:
        for row in csv.DictReader(f,delimiter='\t'):
            positions=sorted(set(int(x) for x in row['residues'].split(',') if x))
            if len(positions)!=int(row['residue_count']) or row['pocket_id'] in residues:
                raise ValueError('Invalid or duplicate residue record')
            residues[row['pocket_id']]=positions
    record=SeqIO.read(source(args.genbank_root/f'{protein}.gb'),'genbank')
    sequence=str(record.seq)
    retained={id:residues[id] for ids in orders.values() for id in ids}
    for id,rs in retained.items():
        if not rs or min(rs)<1 or max(rs)>len(sequence):
            raise ValueError(f'Invalid sequence positions: {id}')
    panels=[]
    cells=0
    for a,b in PAIRS:
        tag=f'{protein}_{a}_{b}_ordered_'
        rows,cols,percent=table(source(folder/(tag+'percentage.csv')))
        cr,cc,counts=table(source(folder/(tag+'counts.csv')))
        if rows!=orders[a] or cols!=orders[b] or cr!=rows or cc!=cols:
            raise ValueError('Matrix order differs from QC')
        for i,id in enumerate(rows):
            for j,jd in enumerate(cols):
                common=len(set(retained[id])&set(retained[jd]))
                expected=100*common/min(len(retained[id]),len(retained[jd]))
                if counts[i][j] is not None and counts[i][j]!=common:
                    raise ValueError(f'Residue/count mismatch: {id}/{jd}')
                if percent[i][j] is not None and (not math.isfinite(percent[i][j]) or not math.isclose(percent[i][j],expected,abs_tol=1e-8)):
                    raise ValueError(f'Residue/percentage mismatch: {id}/{jd}')
                cells+=1
        panels.append({'methods':[a,b],'rows':rows,'columns':cols,'percentage':percent,'counts':counts})
    data={'protein':protein,'methods':METHODS,'orders':orders,'residues':retained,'sequence':sequence,'panels':panels}
    if args.out_dir.exists():
        raise ValueError('Output directory exists; choose a new directory')
    args.out_dir.mkdir(parents=True)
    output=args.out_dir/f'{protein}_pocket_overlap_interactive.html'
    output.write_text(HTML.replace('__DATA__',json.dumps(data,allow_nan=False).replace('<','\\u003c')),encoding='utf-8')
    (args.out_dir/f'{protein}_interactive_qc.json').write_text(json.dumps({'status':'complete','sources':sources,'validated_pairwise_cells':cells,'retained_pockets':{m:len(v) for m,v in orders.items()},'triple_policy':'same index in all three method orders; not asserted biological agreement','output':str(output),'output_sha256':hashlib.sha256(output.read_bytes()).hexdigest()},indent=2)+'\n',encoding='utf-8')
    print(f'Open this HTML in your browser: {output}')

if __name__=='__main__':
    main()
