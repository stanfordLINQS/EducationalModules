(function(root,factory){
  const api=factory(root);
  if(typeof module==='object'&&module.exports)module.exports=api;
  else root.StudyEquations=api;
})(typeof self!=='undefined'?self:this,function(host){
  'use strict';
  function scaleFor(available,natural,min=.8){
    return available>0&&natural>0?Math.max(min,Math.min(1,(available-2)/natural)):1;
  }
  function relevantMutation(mutation){
    // The first-cue marker (data-cue-first) is the fit's own output and changes no equation.
    if(mutation.type==='attributes'&&mutation.attributeName==='data-cue-first')return false;
    // The scroll cue adopt() appends beside each display changes no equation.
    const added=mutation.addedNodes||[];
    if(added.length&&!mutation.removedNodes?.length&&[...added].every(node=>node.nodeType===1&&node.matches?.('.equation-scroll-cue')))return false;
    const el=mutation.target?.nodeType===3?mutation.target.parentElement:mutation.target;
    // Status text and the v3 top bar, Contents drawer and theme menu (2026-12-04) hold no display equation. The observer
    // watches main, which none of the shell's parts sit in; the rail and the outline and practice status lines are gone.
    if(el?.closest?.('.topbar,#contents,#theme-menu,#status,.save-status,#sync-state'))return false;
    // The SDK mounts into .lab-mount, or into the lab root when no mount exists.
    const lab=el?.closest?.('[data-kind="lab"][data-lab-src]');
    const inMount=el?.closest?.('.lab-mount')||(lab&&!lab.querySelector('.lab-mount'));
    if(!inMount)return true;
    const math='.katex,.katex-display,.equation,.equation-body';
    if(el.closest(math))return true;
    // Inspect changed subtrees, not the target's unchanged math siblings.
    // Removed math matters too, including replacement with plain text.
    return [...(mutation.addedNodes||[]),...(mutation.removedNodes||[])].some(node=>
      node.nodeType===1&&(node.matches(math)||node.querySelector(math)));
  }
  // The equation bodies a relevant mutation can have changed: the body holding its target, bodies
  // inside the target's subtree (newly inserted ones among them) and tracked bodies it removed.
  // A body elsewhere keeps its fit; a change to its width reaches it through the ResizeObserver.
  function touchedBodies(mutation,known,out=new Set()){
    const el=mutation.target?.nodeType===3?mutation.target.parentElement:mutation.target;
    const own=el?.closest?.('.equation-body');
    if(own)out.add(own);
    else for(const body of el?.querySelectorAll?.('.equation-body')||[])out.add(body);
    for(const node of mutation.removedNodes||[])if(node.nodeType===1){
      if(known.has(node))out.add(node);
      for(const body of node.querySelectorAll('.equation-body'))if(known.has(body))out.add(body);
    }
    return out;
  }
  // A display in a [hidden] block, or in a closed details outside its summary, has no layout to measure.
  function shown(body){
    const folded='[hidden],details:not([open])';
    for(let el=body.closest(folded);el;el=el.parentElement?.closest(folded)){
      if(el.hidden)return false;
      if(el.open===false&&!el.querySelector(':scope>summary')?.contains(body))return false;
    }
    return true;
  }
  // Each layout read costs a layout of the whole page, so a display is fitted when it comes within 1200 px of the
  // viewport (as figure text is), the rest a few at a time in idle time once the fonts have loaded, and a pass reads
  // all its displays before it writes any. report() and printing fit every display at once.
  const MARGIN='1200px 0px',SLICE=4;
  function install(doc){
    const bodies=new Set(),near=new Set(),fitted=new Set(),parked=new Set(),pending=new Set(),widths=new Map();
    let frame=null,full=false,idle=null,settled=!doc.fonts;
    // Shown scroll cues; the first in document order carries data-cue-first, so a stylesheet can show that cue alone
    // (2026-12-04). The set comes from the fits themselves: no page-wide query, and comparing positions costs no layout.
    const shownCues=new Set();let firstCue=null,cuesChanged=false;
    const schedule=()=>{if(frame===null)frame=host.requestAnimationFrame(flush);};
    // Toggles and layout events refit the displays near the viewport and let idle time retry the unmeasurable ones;
    // a theme or font change also invalidates the fit of every display.
    const queue=()=>{full=true;parked.clear();schedule();};
    const queueAll=()=>{fitted.clear();queue();};
    const io=host.IntersectionObserver?new host.IntersectionObserver(entries=>{
      let any=false;
      for(const {target,isIntersecting} of entries){
        if(!isIntersecting||!bodies.has(target)){near.delete(target);continue;}
        near.add(target);if(!fitted.has(target)){pending.add(target);any=true;}
      }
      if(any)schedule();
    },{rootMargin:MARGIN}):null;
    const isNear=body=>!io||near.has(body);
    // A width change can change a fit; a height change alone, such as the fit's own, cannot.
    const resize=host.ResizeObserver?new host.ResizeObserver(entries=>{
      for(const {target,contentRect} of entries){
        if(!bodies.has(target)||fitted.has(target)&&Math.round(contentRect?.width)===widths.get(target))continue;
        fitted.delete(target);parked.delete(target);pending.add(target);
      }
      if(pending.size)schedule();
    }):null;
    const later=host.requestIdleCallback?fn=>host.requestIdleCallback(fn,{timeout:1000}):host.setTimeout?fn=>host.setTimeout(fn,50):null;
    function flush(){
      frame=null;
      const list=new Set();
      if(full){full=false;discover();for(const body of bodies)if(isNear(body))list.add(body);}
      for(const body of pending){
        if(!body.isConnected){drop(body);continue;}
        const fresh=!bodies.has(body);adopt(body);
        if(fresh||isNear(body))list.add(body);else fitted.delete(body);
      }
      pending.clear();fitMany(list);soon();
    }
    // Idle completion: displays never near the viewport, or invalidated while far from it, are fitted a few per slice.
    function soon(){
      if(idle!==null||!settled||!later)return;
      for(const body of bodies)if(!fitted.has(body)&&!parked.has(body)){idle=later(complete);return;}
    }
    // Another slice runs only while the idle period has room for one more of the same measured cost.
    function complete(deadline){
      idle=null;let cost;
      do{
        const list=[],start=host.performance?.now()||0;
        for(const body of bodies)if(!fitted.has(body)&&!parked.has(body)&&list.push(body)>=SLICE)break;
        if(!list.length)return;
        fitMany(list);cost=(host.performance?.now()||0)-start;
      }while(deadline?.timeRemaining?.()>cost);
      soon();
    }
    function fitMany(list){
      const live=[];
      for(const body of list){
        if(!body.isConnected){drop(body);continue;}
        if(shown(body)&&body.getClientRects().length&&body.clientWidth!==0)live.push(body);
        else{fitted.delete(body);parked.add(body);}
      }
      // Whole-batch phases alternate writes and reads: one layout per read phase, not per display.
      for(const body of live)body.style.fontSize='';
      const fits=live.map(body=>({body,base:parseFloat(host.getComputedStyle(body).fontSize),natural:body.scrollWidth,available:body.clientWidth}));
      for(const f of fits){
        f.scale=f.natural>f.available+1?scaleFor(f.available,f.natural):1;
        f.body.style.fontSize=f.base*f.scale+'px';f.body.dataset.equationScale=String(f.scale);
      }
      for(const f of fits)f.overflow=f.body.scrollWidth>f.body.clientWidth+2;
      for(const {body,overflow} of fits){
        body.closest('.equation').classList.toggle('equation-overflow',overflow);
        const cue=body.parentNode.querySelector('.equation-scroll-cue');
        if(cue.hidden!==!overflow){cue.hidden=!overflow;cuesChanged=true;}
        if(overflow)shownCues.add(cue);else shownCues.delete(cue);
        if(overflow){body.tabIndex=0;body.setAttribute('role','region');body.setAttribute('aria-label','Equation; use left and right arrow keys to scroll');}
        else{body.removeAttribute('tabindex');body.removeAttribute('role');body.removeAttribute('aria-label');}
      }
      for(const f of fits){f.width=f.body.clientWidth;f.end=f.body.scrollLeft+f.width>=f.body.scrollWidth-2;f.start=f.body.scrollLeft<=2;}
      for(const f of fits){
        f.body.dataset.scrollEnd=String(f.end);f.body.dataset.scrollStart=String(f.start);
        widths.set(f.body,f.width);fitted.add(f.body);parked.delete(f.body);
      }
      if(cuesChanged)markFirstCue();
    }
    // Rewritten only after a cue was shown or hidden or a display with a shown cue left, and only where it moves.
    function markFirstCue(){
      cuesChanged=false;let first=null;
      for(const cue of shownCues){
        if(!cue.isConnected){shownCues.delete(cue);continue;}
        // DOCUMENT_POSITION_PRECEDING (2): this cue comes before the earliest so far.
        if(!first||first.compareDocumentPosition(cue)&2)first=cue;
      }
      if(first===firstCue)return;
      firstCue?.removeAttribute('data-cue-first');first?.setAttribute('data-cue-first','');firstCue=first;
    }
    function edge(body){
      body.dataset.scrollEnd=String(body.scrollLeft+body.clientWidth>=body.scrollWidth-2);
      body.dataset.scrollStart=String(body.scrollLeft<=2);
    }
    function adopt(body){
      if(bodies.has(body))return;
      bodies.add(body);resize?.observe(body);io?.observe(body);
      const cue=doc.createElement('small');cue.className='equation-scroll-cue';cue.textContent='Scroll → (or use arrow keys)';cue.hidden=true;body.parentNode.append(cue);
      body.addEventListener('scroll',()=>edge(body),{passive:true});
      body.addEventListener('keydown',e=>{
        const moves={ArrowLeft:-80,ArrowRight:80,Home:-body.scrollWidth,End:body.scrollWidth};
        if(body.tabIndex===0&&e.key in moves){e.preventDefault();body.scrollLeft+=moves[e.key];}
      });
    }
    function drop(body){
      if(!bodies.delete(body))return;
      const cue=body.parentNode?.querySelector?.('.equation-scroll-cue');if(cue&&shownCues.delete(cue))cuesChanged=true;
      resize?.unobserve(body);io?.unobserve(body);
      near.delete(body);fitted.delete(body);parked.delete(body);widths.delete(body);
    }
    function discover(){
      for(const body of doc.querySelectorAll('.equation-body'))adopt(body);
      for(const body of bodies)if(!body.isConnected)drop(body);
    }
    // Discovers every display and fits those near the viewport (every display without an IntersectionObserver).
    function fitAll(){discover();fitMany([...bodies].filter(isNear));}
    function fitEvery(){discover();fitMany([...bodies]);}
    function report({all=false}={}){
      const restore=[];
      // Synchronous audit only: restore before painting or queued details toggle events. The scroll cues stay as the
      // fit left them: a shown cue (flex-basis 100%) squeezes a display that does not overflow to zero width.
      if(all)for(const el of doc.querySelectorAll('details:not([open]),[hidden]:not(.equation-scroll-cue)')){
        if(el.tagName==='DETAILS'){restore.push(()=>el.open=false);el.open=true;}
        if(el.hidden){restore.push(()=>el.hidden=true);el.hidden=false;}
      }
      fitEvery();
      const result=[...bodies].filter(b=>b.clientWidth>0).map((b,i)=>{
        const eq=b.closest('.equation');
        return {id:eq.id||eq.dataset.equationRef||`unlabelled-${i+1}`,line:Number(eq.dataset.sourceLine)||null,
          modelCard:!!eq.closest('.model-card'),width:b.clientWidth,scrollWidth:b.scrollWidth,scale:Number(b.dataset.equationScale),overflow:b.scrollWidth>b.clientWidth+2,
          scrollAccessible:b.scrollWidth<=b.clientWidth+2||(b.tabIndex===0&&!b.parentNode.querySelector('.equation-scroll-cue').hidden)};
      });
      if(restore.length){restore.reverse().forEach(fn=>fn());fitEvery();}
      return result;
    }
    // An opened panel's displays already near the viewport are fitted in the next frame; the others re-enter the
    // IntersectionObserver, which reports where they now are (a details parsed open also fires toggle, far or near).
    function toggled(event){
      const panel=event?.target;
      if(panel?.open===true)for(const body of panel.querySelectorAll('.equation-body')){
        if(!bodies.has(body)||isNear(body))pending.add(body);else{io.unobserve(body);io.observe(body);}
      }
      queue();
    }
    // The window's width reaches each display through the ResizeObserver; printing fits all, after navigation.js
    // (installed first) has opened every panel.
    host.addEventListener('resize',queue);host.addEventListener('study:theme',queueAll);host.addEventListener('beforeprint',fitEvery);
    doc.addEventListener('toggle',toggled,true);doc.addEventListener('study:layout',queue);
    const main=doc.querySelector?.('main');
    // A mutation refits only the bodies it touched, so a lab redraw costs no page-wide layout.
    if(main)new host.MutationObserver(mutations=>{
      let relevant=false;
      for(const mutation of mutations)if(relevantMutation(mutation)){relevant=true;touchedBodies(mutation,bodies,pending);}
      if(relevant)schedule();
    }).observe(main,{childList:true,characterData:true,subtree:true});
    doc.fonts?.addEventListener?.('loadingdone',queueAll);
    doc.fonts?.ready.then(()=>{settled=true;queueAll();});
    fitAll();
    return {fitAll,report};
  }
  return {scaleFor,relevantMutation,touchedBodies,install};
});
