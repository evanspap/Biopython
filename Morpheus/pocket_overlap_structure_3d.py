"""Embed the pinned NGL viewer and an AlphaFold PDB in panel A, offline.

No changes to overlap data or heatmap interactions. B-factor is interpreted as
pLDDT; supply AlphaFold structures with the intended residue numbering.
"""
import base64
import re
from pathlib import Path

DEFAULT_NGL = Path(__file__).resolve().parent / 'vendor' / 'ngl-2.0.0-dev.39.js'


def embed_structure(html, protein, pdb, ngl_js=DEFAULT_NGL):
    if not protein.isalnum():
        raise ValueError('Protein identifier must be alphanumeric')
    if not any(line.startswith('ATOM  ') for line in Path(pdb).read_text().splitlines()):
        raise ValueError('Structure PDB contains no ATOM records')
    original_payload=re.search(r"JSON.parse\(atob\('([^']+)'\)\)",html).group(1)
    css="""
    #A{display:flex;flex-direction:column;gap:4px;padding:6px}
    #A .structure-heading{display:flex;align-items:center;justify-content:space-between;gap:6px;flex:0 0 auto}
    #A .structure-actions{display:flex;gap:5px;flex-shrink:0}
    #structure-viewer{position:relative;flex:1 1 0;min-height:60px;width:100%;overflow:hidden;border-radius:3px;background:white;touch-action:none}
    #structure-viewer canvas{cursor:grab;position:absolute}
    #structure-viewer canvas:active{cursor:grabbing}
    #A .structure-help{flex:0 0 auto;font-size:10px;color:#435063;line-height:1.35}
    #structure-state{font-size:10px;color:#435063;flex:0 0 auto}
    #structure-state.failure{color:#812a12;background:#ffe8e3;padding:4px}
    .confidence-key{display:flex;gap:8px;flex-wrap:wrap}
    .confidence-key i{display:inline-block;width:8px;height:8px;margin-right:3px}
    """
    html=html.replace('</style>',css+'\n</style>',1)
    panel="""<section class="panel" id="A">
    <div class="structure-heading"><h2>A &mdash; AK2 &middot; interactive 3D</h2><div class="structure-actions"><button id="structure-reset" type="button" disabled>Reset view</button><button id="structure-spin" type="button" aria-pressed="false" disabled>Spin</button></div></div>
    <div id="structure-viewer" role="img" aria-label="Interactive AlphaFold model of AK2. Drag to rotate and scroll to zoom."></div>
    <div id="structure-state" role="status" aria-live="polite">Loading AK2 structure...</div>
    <div class="structure-help">Drag to rotate &middot; scroll/pinch to zoom &middot; right-drag to pan<br>
    <div class="confidence-key"><span>AlphaFold confidence (pLDDT):</span><span><i style="background:#0000ff"></i>&ge;90</span><span><i style="background:#00ffff"></i>70-90</span><span><i style="background:#ffff00"></i>50-70</span><span><i style="background:#ffa500"></i>&lt;50</span></div></div>
    </section>"""
    html,n=re.subn(r'<section class="panel" id="A">.*?</section>',lambda _:panel.replace("AK2", protein),html,count=1,flags=re.S)
    if n!=1: raise ValueError('Expected one panel A in HTML template')
    old="document.getElementById('structure').src=data.image;"
    if old not in html: raise ValueError('Expected image initialization in HTML template')
    html=html.replace(old,'// Panel A uses the embedded AlphaFold model below.',1)
    html=re.sub(r'<title>.*?</title>',f'<title>{protein} - interactive 3D structure and pocket overlaps</title>',html,count=1)
    ngl=Path(ngl_js).read_text(encoding='utf-8')
    ngl=re.sub(r'</script',r'<\\/script',ngl,flags=re.I)
    pdb64=base64.b64encode(Path(pdb).read_bytes()).decode('ascii')
    viewer=r"""
    <script>
    (async function initializeStructure(){
     'use strict';
     const status=document.getElementById('structure-state');
     try {
      if(!window.NGL)throw new Error('The embedded 3D viewer could not start.');
      const stage=new NGL.Stage('structure-viewer',{backgroundColor:'white',sampleLevel:0});
      window.structureStage=stage;
      const colors=NGL.ColormakerRegistry.addScheme(function(){
       this.atomColor=function(atom){const b=atom.bfactor;return b<50?0xffa500:b<70?0xffff00:b<90?0x00ffff:0x0000ff;};
      });
      const pdbText=atob('__PDB_BASE64__');
      const component=await stage.loadFile(new Blob([pdbText],{type:'text/plain'}),{ext:'pdb',name:'__PROTEIN__ - AlphaFold model',defaultRepresentation:false,useWorker:false});
      component.addRepresentation('cartoon',{colorScheme:colors,quality:'medium'});
      stage.handleResize();component.autoView(0);
      window.structureComponent=component;
      const reset=document.getElementById('structure-reset'),spin=document.getElementById('structure-spin');
      let spinning=false;
      reset.disabled=false;spin.disabled=false;
      spin.onclick=function(){spinning=!spinning;stage.setSpin(spinning);spin.textContent=spinning?'Stop spin':'Spin';spin.setAttribute('aria-pressed',String(spinning));};
      reset.onclick=function(){spinning=false;stage.setSpin(false);spin.textContent='Spin';spin.setAttribute('aria-pressed','false');component.autoView(300);};
      new ResizeObserver(()=>stage.handleResize()).observe(document.getElementById('structure-viewer'));
      window.addEventListener('resize',()=>stage.handleResize());
      status.textContent='__PROTEIN__ | '+component.structure.residueStore.count+' residues | full AlphaFold model';
      status.dataset.ready='true';
     } catch(error){
      status.textContent='3D view unavailable: '+error.message+' Please open in a browser with WebGL enabled. The overlap panels remain available.';
      status.classList.add('failure');status.dataset.ready='false';console.error(error);
     }
    })();
    </script>
    """.replace('__PDB_BASE64__',pdb64).replace('__PROTEIN__',protein)
    html=html.replace('</html>','<script>\n'+ngl+'\n</script>\n'+viewer+'</html>')
    assert re.search(r"JSON.parse\(atob\('([^']+)'\)\)",html).group(1)==original_payload
    return html
