(function(root,factory){
  const api=factory();
  if(typeof module==='object'&&module.exports)module.exports=api;
  else root.StudyCapabilityMap=api;
})(typeof self!=='undefined'?self:this,function(){
  'use strict';
  // Rows hold at most three modules (wider layers wrap); the grid always offers three slots,
  // so a chain draws one centred box per row instead of a full-width bar.
  const PER_ROW=3,SLOTS=3;
  // A hovered card is selected only once the pointer has rested on it this long, so a pointer crossing the map on its
  // way to the detail panel leaves the selection where it was (2026-12-05).
  const HOVER_MS=120;
  function dependencyGraph(modules){
    const byId=new Map(modules.map(m=>[m.id,m])),ancestors=new Map(),depths=new Map(),visiting=new Set();
    function visit(id){
      if(ancestors.has(id))return ancestors.get(id);
      if(visiting.has(id))throw new Error('Dependency cycle at '+id);
      if(!byId.has(id))throw new Error('Unknown prerequisite '+id);
      visiting.add(id);
      const all=new Set(),required=byId.get(id).requires||[];
      let depth=0;
      for(const parent of required){all.add(parent);for(const a of visit(parent))all.add(a);depth=Math.max(depth,depths.get(parent)+1);}
      visiting.delete(id);ancestors.set(id,all);depths.set(id,depth);return all;
    }
    modules.forEach(m=>visit(m.id));
    // Displayed numbers order rows and lists; ids may differ from numbers. Without numbers, keep the given order.
    const key=id=>{const n=Number(byId.get(id)?.number);return Number.isFinite(n)?n:Infinity;};
    const byNumber=(a,b)=>(key(a)-key(b))||0;
    const nodes=modules.map(m=>{
      const requires=[...new Set(m.requires||[])];
      // Drop u → v only when another prerequisite of v already depends on u.
      const immediate=requires.filter(u=>!requires.some(w=>w!==u&&ancestors.get(w).has(u))).sort(byNumber);
      const indirect=[...ancestors.get(m.id)].filter(u=>!immediate.includes(u)).sort(byNumber);
      // Every transitive prerequisite, immediate and indirect, in displayed order (the full tree, 2026-12-05).
      const all=[...ancestors.get(m.id)].sort(byNumber);
      return {...m,requires,immediate,indirect,ancestors:all,opens:[],depth:depths.get(m.id),unlocks:modules.filter(n=>(n.requires||[]).includes(m.id)).map(n=>n.id)};
    });
    const node=new Map(nodes.map(n=>[n.id,n]));
    // "Opens" are the direct dependants in the reduced graph, not every module that lists this one.
    for(const n of [...nodes].sort((a,b)=>byNumber(a.id,b.id)))for(const u of n.immediate)node.get(u).opens.push(n.id);
    const layers=[];
    for(const depth of [...new Set(nodes.map(n=>n.depth))].sort((a,b)=>a-b)){
      const layer=nodes.filter(n=>n.depth===depth).sort((a,b)=>byNumber(a.id,b.id));
      for(let i=0;i<layer.length;i+=PER_ROW)layers.push(layer.slice(i,i+PER_ROW));
    }
    const slots=Math.max(SLOTS,...layers.map(l=>l.length));
    // Row r of length L in a grid of 2·slots columns: box i starts at 1+(slots−L)+2i and spans two columns, so rows centre.
    layers.forEach((layer,r)=>layer.forEach((n,i)=>Object.assign(n,{row:r+1,column:1+(slots-layer.length)+2*i,span:2})));
    return {nodes,edges:nodes.flatMap(n=>n.immediate.map(from=>({from,to:n.id}))),columns:2*slots,rows:layers.map(l=>l.map(n=>n.id))};
  }
  // The prerequisite tree behind a module (the course owner, 2026-12-05: "the going back to pre-reqs, it just goes to
  // direct prereqs, I want lighter lines that have the full tree going all the way back"): every edge of the reduced
  // graph that ends at one of its transitive prerequisites, so each earlier module is joined to its own immediate
  // prerequisites, edge by edge back to the start. The module's own direct links (immediate, opens) are not included.
  function ancestorEdges(graph,id){
    const byId=new Map(graph.nodes.map(n=>[n.id,n])),node=byId.get(id);
    return node?node.ancestors.flatMap(to=>byId.get(to).immediate.map(from=>({from,to}))):[];
  }
  function moduleProgress(ids,items={},visited=false){
    const total=ids.length,done=ids.filter(id=>items[id]?.attempts?.length).length;
    const state=total>0&&done===total?'practiced':done||visited?'visited':'unvisited';
    return {total,done,state,label:{unvisited:'Not started',visited:'In progress',practiced:'Practised'}[state]};
  }
  const esc=s=>String(s??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
  const pad=n=>String(n).padStart(2,'0');
  const joinAnd=a=>a.length<2?a.join(''):a.slice(0,-1).join(', ')+' and '+a[a.length-1];
  const capabilityText=c=>typeof c==='string'?c:c?.text||'';
  // The course plan: the server renders the map, the list and the intro panel; this adds selection,
  // the edges of the selected module and its detail panel. Each card is a link to its module (the course owner, 2026-12-05: "on
  // the course plan, i should be able to click and it should take me to that module"): a mouse or pen resting on a card
  // and keyboard focus select it, a click or Enter follows the link, and on touch, which has no hover, a first tap on
  // a card selects it and a tap on the selected card opens it.
  function installPlan(document,section){
    const host=document.defaultView,map=section.querySelector('.plan-map'),svg=section.querySelector('.plan-edges'),panel=section.querySelector('.plan-detail'),status=section.querySelector('.plan-status');
    if(!map||!svg||!panel)return;
    let data,graph;
    try{data=JSON.parse(document.getElementById('study-page-data').textContent);}catch{return;}
    const modules=data.modules||[],known=new Set(modules.map(m=>m.id));
    // A release may omit a prerequisite; it is shown as text and left out of the drawn graph.
    try{graph=dependencyGraph(modules.map(m=>({...m,requires:(m.requires||[]).filter(id=>known.has(id))})));}catch{return;}
    let absentLabels={};try{absentLabels=JSON.parse(section.dataset.absent||'{}');}catch{}
    const byId=new Map(graph.nodes.map(n=>[n.id,n])),order=modules.map(m=>m.id);
    const number=id=>byId.get(id)?.number??order.indexOf(id)+1;
    const nodeEl=new Map([...map.querySelectorAll('[data-map-node]')].map(el=>[el.dataset.mapNode,el]));
    if(!order.every(id=>nodeEl.has(id)))return;
    const absent=id=>(modules.find(m=>m.id===id)?.requires||[]).filter(r=>!known.has(r));
    const introHTML=panel.innerHTML,wrap=map.parentElement;
    const refresh=()=>document.dispatchEvent(new host.CustomEvent('study:progress-refresh'));
    // pointerDown: the pointer type of a press on the map whose click has not arrived yet ('' when the browser gives
    // none), so the focus a press moves to a card does not select it; null when no press is pending.
    // hoverId and hoverTimer: the card a mouse or pen has just entered and its pending selection.
    let selected=null,pointerDown=null,quietFocus=false,hoverId=null,hoverTimer=null;
    const cancelHover=()=>{if(hoverTimer!==null)host.clearTimeout(hoverTimer);hoverTimer=null;hoverId=null;};
    // Focus moves to the node without selecting it again; a node outside the viewport is scrolled into view
    // (smoothly only where the page's scroll-behavior allows motion), so focus is never left off-screen.
    const focusNode=id=>{
      const el=nodeEl.get(id);quietFocus=true;el.focus({preventScroll:true});quietFocus=false;
      const r=el.getBoundingClientRect();
      if(r.top<0||r.bottom>host.innerHeight)el.scrollIntoView({block:'nearest'});
    };
    function announce(){
      if(!status)return;
      if(!selected){status.textContent='Selection cleared.';return;}
      const n=byId.get(selected),names=ids=>joinAnd(ids.map(id=>'Module '+number(id)));
      status.textContent=`Module ${number(selected)}, ${n.title}. `+(n.immediate.length?`Builds on ${names(n.immediate)}. `:'Needs no earlier module. ')+(n.indirect.length?`${n.ancestors.length} earlier modules in all. `:'')+(n.opens.length?`Opens ${names(n.opens)}.`:'Opens no later module yet.');
    }
    function select(id,speak=true){
      cancelHover(); // any other way of selecting, or clearing, overrides a pending hover
      selected=id&&byId.has(id)?id:null;
      map.classList.toggle('has-sel',!!selected);
      const n=selected&&byId.get(selected);
      for(const [mid,el] of nodeEl){
        const isSel=mid===selected,isPre=!!n&&n.immediate.includes(mid),isPost=!!n&&n.opens.includes(mid),isAncestor=!!n&&n.indirect.includes(mid);
        el.classList.toggle('is-sel',isSel);el.classList.toggle('is-pre',isPre);el.classList.toggle('is-post',isPost);el.classList.toggle('is-ancestor',isAncestor);
        const tag=el.querySelector('.tag');if(tag)tag.textContent=isPre?`needed for ${pad(number(selected))}`:isPost?`needs ${pad(number(selected))}`:'';
      }
      draw(true);renderDetail();
      if(speak)announce();
    }
    // Edges run through the gaps between boxes, so no curve crosses a card.
    function draw(animate=false){
      while(svg.firstChild)svg.removeChild(svg.firstChild);
      if(!selected||!map.getClientRects().length)return;
      const mb=map.getBoundingClientRect(),W=mb.width,R={};
      for(const [id,el] of nodeEl){const r=el.getBoundingClientRect();R[id]={l:r.left-mb.left,r:r.right-mb.left,t:r.top-mb.top,b:r.bottom-mb.top,w:r.width,cx:(r.left+r.right)/2-mb.left};}
      const rows=graph.rows.map(ids=>{
        const rs=ids.map(id=>R[id]).sort((a,b)=>a.l-b.l),row={t:Math.min(...rs.map(r=>r.t)),b:Math.max(...rs.map(r=>r.b)),gaps:[]};
        let cur=-10;rs.forEach(r=>{if(r.l-cur>6)row.gaps.push([cur,r.l]);cur=r.r;});if(W+10-cur>6)row.gaps.push([cur,W+10]);
        return row;
      });
      // The lighter prerequisite tree first, so the selected module's own links are drawn over it.
      const n=byId.get(selected),edges=[...ancestorEdges(graph,selected).map(e=>({...e,kind:'anc'})),...n.immediate.map(p=>({from:p,to:selected,kind:'pre'})),...n.opens.map(c=>({from:selected,to:c,kind:'post'}))];
      for(const e of edges){
        const A=R[e.from],B=R[e.to],sx=A.cx,sy=A.b,ex=B.cx,ey=B.t;e.way=[];
        for(let k=byId.get(e.from).row;k<byId.get(e.to).row-1;k++){
          const row=rows[k],ym=(row.t+row.b)/2,xi=sx+(ym-sy)/(ey-sy)*(ex-sx);let best=null;
          row.gaps.forEach((gap,i)=>{const margin=Math.min(14,(gap[1]-gap[0])/2),x=Math.max(gap[0]+margin,Math.min(gap[1]-margin,xi)),d=Math.abs(x-xi);if(!best||d<best.d)best={x,d,i,gap,k};});
          e.way.push(best);
        }
      }
      // Parallel lanes where several links share one gap.
      const lanes={};
      edges.forEach(e=>e.way.forEach(w=>(lanes[w.k+':'+w.i]||=[]).push({e,w})));
      Object.values(lanes).forEach(group=>{if(group.length<2)return;
        group.sort((a,b)=>(R[a.e.from].cx+R[a.e.to].cx)-(R[b.e.from].cx+R[b.e.to].cx));
        group.forEach((o,j)=>{o.w.x=Math.max(o.w.gap[0]+4,Math.min(o.w.gap[1]-4,o.w.x+(j-(group.length-1)/2)*6));});});
      // Spread the ports on each card: links arriving on its top, links leaving from its bottom. The selected card's
      // ports are spread as before; a card in the prerequisite tree spreads its own links the same way.
      const spread=(S,list,key,set)=>{list.sort((a,b)=>key(a)-key(b));const count=list.length;list.forEach((e,j)=>set(e,count===1?S.cx:S.l+S.w*(0.24+0.52*j/(count-1))));};
      edges.forEach(e=>{e.sx=R[e.from].cx;e.ex=R[e.to].cx;});
      for(const id of new Set(edges.flatMap(e=>[e.from,e.to]))){
        spread(R[id],edges.filter(e=>e.to===id),e=>e.way.length?e.way[e.way.length-1].x:R[e.from].cx,(e,x)=>e.ex=x);
        spread(R[id],edges.filter(e=>e.from===id),e=>e.way.length?e.way[0].x:R[e.to].cx,(e,x)=>e.sx=x);
      }
      const NS='http://www.w3.org/2000/svg',g=document.createElementNS(NS,'g');
      if(animate)g.setAttribute('class','enter');
      for(const e of edges){
        const pts=[{x:e.sx,y:R[e.from].b}];
        e.way.forEach(w=>pts.push({x:w.x,y:rows[w.k].t},{x:w.x,y:rows[w.k].b}));
        pts.push({x:e.ex,y:R[e.to].t});
        let d=`M${pts[0].x.toFixed(1)},${pts[0].y.toFixed(1)}`;
        for(let i=1;i<pts.length;i++){const p=pts[i-1],q=pts[i];
          if(i%2===0)d+=` L${q.x.toFixed(1)},${q.y.toFixed(1)}`;
          else{const h=(q.y-p.y)*0.55;d+=` C${p.x.toFixed(1)},${(p.y+h).toFixed(1)} ${q.x.toFixed(1)},${(q.y-h).toFixed(1)} ${q.x.toFixed(1)},${q.y.toFixed(1)}`;}}
        const path=document.createElementNS(NS,'path');path.setAttribute('d',d);path.setAttribute('class',e.kind);path.dataset.from=e.from;path.dataset.to=e.to;g.appendChild(path);
        for(const p of [pts[0],pts[pts.length-1]]){const c=document.createElementNS(NS,'circle');c.setAttribute('cx',p.x.toFixed(1));c.setAttribute('cy',p.y.toFixed(1));c.setAttribute('r',e.kind==='anc'?'1.8':'2.6');c.setAttribute('class',e.kind);g.appendChild(c);}
      }
      svg.appendChild(g);
    }
    const swatch='<svg width="22" height="8" aria-hidden="true" focusable="false"><line x1="1" y1="4" x2="21" y2="4"/></svg>';
    const rel=(id,kind)=>`<li><button type="button" class="rel ${kind}" data-go="${esc(id)}">${swatch}<span class="map-number">${esc(pad(number(id)))}</span><span>${esc(byId.get(id).title)}</span></button></li>`;
    const absentRel=id=>`<li><span class="rel pre is-absent">${swatch}<span>${esc(absentLabels[id]||id)}</span></span></li>`;
    function renderDetail(){
      if(!selected){panel.innerHTML=introHTML;refresh();return;}
      const n=byId.get(selected),missing=absent(selected),num=number(selected);
      const pre=[...n.immediate.map(id=>rel(id,'pre')),...missing.map(absentRel)];
      panel.innerHTML=`<p class="eyebrow">Module ${esc(num)}${n.minutes?` · ${esc(n.minutes)} minutes`:''}</p>`+
        `<h3><a href="${esc(n.id)}.html">${esc(n.title)}</a></h3>${n.nav?`<p class="kw">${esc(n.nav)}</p>`:''}`+
        `<div class="plan-detail-grid"><div class="plan-relations"><p class="eyebrow">Builds on</p>`+
        (pre.length?`<ul class="plan-pre">${pre.join('')}</ul>`:'<p class="plan-none">Nothing earlier in the course; you can start here.</p>')+
        (n.indirect.length?`<p class="plan-via">and, through ${n.immediate.length===1?'it':'them'}, on ${esc(joinAnd(n.indirect.map(id=>'Module '+number(id))))}</p><p class="plan-via plan-count">${n.ancestors.length} earlier modules in all; the lighter lines on the map trace them back.</p>`:'')+
        `<p class="eyebrow">Opens</p>`+(n.opens.length?`<ul class="plan-post">${n.opens.map(id=>rel(id,'post')).join('')}</ul>`:'<p class="plan-none">No later module builds on it yet.</p>')+
        `</div><div class="plan-outcomes-block"><p class="eyebrow">After this module you can</p><ul class="plan-outcomes">${(n.capabilities||[]).map(c=>`<li>${esc(capabilityText(c))}</li>`).join('')}</ul>`+
        `<div class="plan-foot" data-progress-module="${esc(n.id)}" data-progress="unvisited"><progress class="map-progress" value="0" max="1" aria-label="Practice items attempted in Module ${esc(num)}"></progress>`+
        `<span><span class="progress-done">0</span> of <span class="progress-total">0</span> practised · <span class="progress-status">Not started</span></span>`+
        `<a href="${esc(n.id)}.html">Open Module ${esc(num)} →</a></div></div></div>`;
      refresh();
    }
    panel.addEventListener('click',ev=>{const b=ev.target.closest('[data-go]');if(!b||!byId.has(b.dataset.go))return;const id=b.dataset.go;select(id);focusNode(id);});
    const cardOf=ev=>{const el=ev.target?.closest?.('[data-map-node]');return el&&map.contains(el)?el:null;};
    // A mouse or pen resting on a card for HOVER_MS selects it; leaving the card first, or entering another, cancels.
    // Leaving a card or the map keeps the selection, so the pointer can travel to the detail panel.
    map.addEventListener('pointerover',ev=>{
      const el=cardOf(ev);if(!el||ev.pointerType==='touch')return;
      const id=el.dataset.mapNode;if(hoverId===id)return; // still inside the same card
      cancelHover();if(selected===id)return;
      hoverId=id;hoverTimer=host.setTimeout(()=>{hoverTimer=null;hoverId=null;if(selected!==id)select(id);},HOVER_MS);
    });
    map.addEventListener('pointerout',ev=>{
      const el=cardOf(ev);if(!el||el.dataset.mapNode!==hoverId)return;
      if(ev.relatedTarget&&el.contains(ev.relatedTarget))return; // between the card's own spans
      cancelHover();
    });
    map.addEventListener('pointerdown',ev=>{pointerDown=ev.pointerType||'';});
    map.addEventListener('focusin',ev=>{const el=cardOf(ev);if(!el||pointerDown!==null||quietFocus)return;if(selected!==el.dataset.mapNode)select(el.dataset.mapNode);});
    map.addEventListener('click',ev=>{
      const el=cardOf(ev),type=pointerDown;pointerDown=null;
      if(!el){if(type!==null&&selected)select(null);return;}
      // Mouse, pen, keyboard Enter and a browser without pointer events follow the link. A tap opens only the
      // selected card; on any other card it selects instead.
      const id=el.dataset.mapNode;
      if(type==='touch'&&selected!==id){ev.preventDefault();select(id);}
    });
    wrap.addEventListener('click',ev=>{if(ev.target===wrap&&selected)select(null);});
    document.addEventListener('pointercancel',()=>{pointerDown=null;});
    document.addEventListener('keydown',ev=>{
      pointerDown=null;if(ev.key==='Escape')cancelHover();
      if(ev.defaultPrevented||ev.altKey||ev.ctrlKey||ev.metaKey)return;
      if(ev.key==='Escape'&&selected){
        if(document.querySelector('dialog[open]'))return;
        const previous=selected,inPanel=panel.contains(document.activeElement);select(null);
        if(inPanel)focusNode(previous);return;
      }
      const el=ev.target?.closest?.('[data-map-node]');if(!el||!map.contains(el))return;
      const id=el.dataset.mapNode,index=order.indexOf(id);let to=null;
      if(ev.key==='ArrowRight')to=order[index+1];
      else if(ev.key==='ArrowLeft')to=order[index-1];
      else if(ev.key==='Home')to=order[0];
      else if(ev.key==='End')to=order[order.length-1];
      else if(ev.key==='ArrowDown'||ev.key==='ArrowUp'){
        const target=graph.rows[byId.get(id).row-1+(ev.key==='ArrowDown'?1:-1)];
        if(target){const centre=e=>{const r=e.getBoundingClientRect();return r.left+r.width/2;},cx=centre(el);
          to=[...target].sort((a,b)=>Math.abs(centre(nodeEl.get(a))-cx)-Math.abs(centre(nodeEl.get(b))-cx))[0];}
      }
      if(to){ev.preventDefault();nodeEl.get(to).focus();}
    });
    let frame;
    const schedule=()=>{host.cancelAnimationFrame(frame);frame=host.requestAnimationFrame(()=>draw());};
    if(host.ResizeObserver)new host.ResizeObserver(schedule).observe(map);
    host.addEventListener('resize',schedule);document.fonts?.ready.then(schedule);
  }
  // Course offerings (the course owner asked on 2026-12-05 to click a course's code and see the modules specific to
  // that course highlighted). Each chip carries its offering's module ids; pressed chips highlight the union of their
  // modules on the map and in the narrow list and dim the rest. A press toggles the chip. A module selection keeps its
  // own links and dimming; highlighted boxes keep their mark under it.
  function installOfferings(document,section){
    const chips=[...section.querySelectorAll('button.offering[data-offering-modules]')];
    if(!chips.length)return;
    const status=section.querySelector('.plan-status'),targets=[...section.querySelectorAll('.plan-node[data-map-node],.plan-item[data-progress-module]')];
    const modulesOf=chip=>chip.dataset.offeringModules.split(/\s+/).filter(Boolean);
    function apply(){
      const pressed=chips.filter(chip=>chip.getAttribute('aria-pressed')==='true'),on=new Set(pressed.flatMap(modulesOf));
      section.classList.toggle('has-offer',pressed.length>0);
      for(const el of targets)el.classList.toggle('is-offered',on.has(el.dataset.mapNode||el.dataset.progressModule));
      if(status)status.textContent=pressed.length?`Highlighting ${joinAnd(pressed.map(chip=>chip.dataset.offeringLabel))}: ${on.size} module${on.size===1?'':'s'}.`:'Highlight cleared.';
    }
    for(const chip of chips)chip.addEventListener('click',()=>{chip.setAttribute('aria-pressed',String(chip.getAttribute('aria-pressed')!=='true'));apply();});
  }
  function install(document){
    for(const section of document.querySelectorAll('.course-plan')){installPlan(document,section);installOfferings(document,section);}
  }
  return {dependencyGraph,ancestorEdges,moduleProgress,install};
});
