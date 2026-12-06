(function(){
  'use strict';
  const data=JSON.parse(document.getElementById('study-page-data').textContent),store=window.StudyStore,$=(selector,scope=document)=>scope.querySelector(selector),all=(selector,scope=document)=>[...scope.querySelectorAll(selector)];
  const itemIndex=StudyPractice.itemIndex(data),printState=StudyNavigation.installPrint(document,window);
  // Course-wide targets and the other modules' practice titles live in assets/course-index.js, read on first need (2026-12-04).
  const courseIndex=window.StudyCourseIndex||{data:null,status:'failed',load(callback){const none=Promise.resolve(null);if(callback)none.then(callback);return none;}};
  function adoptCourseIndex(index){
    // Only ids this page already counts gain titles, so a stale cached index cannot change progress totals.
    for(const [id,info] of Object.entries(index?.itemIndex||{}))if(Object.hasOwn(itemIndex,id)&&!itemIndex[id].title)itemIndex[id]={...itemIndex[id],...info};
    return index;
  }
  if(courseIndex.data)adoptCourseIndex(courseIndex.data);
  const text=(el,value)=>{if(el&&el.textContent!==String(value))el.textContent=String(value);};
  const attr=(el,name,value)=>{if(el&&el.getAttribute(name)!==String(value))el.setAttribute(name,String(value));};
  const esc=s=>String(s??'').replace(/[&<>"']/g,c=>({
    '&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'
  }
  [c]));
  let statusTimer,refreshReview=()=>{};
  const practiceRefreshers=new Map(),notesRefreshers=new Map();
  const draftBuffer=store.createDraftBuffer((id,value)=>{
    store.saveDraft(id,value);
    const el=document.getElementById(id),line=el?.querySelector('.save-status');
    if(line&&el.querySelector('.exercise-answer')?.value===value)savedLocally(line);
  });
  const notesBuffer=store.createDraftBuffer((key,value)=>{
    const [collection,id]=key.split(':'),note=collection==='labs'?store.saveLabNotes(id,value):store.saveNotes(id,value);
    for(const [el] of notesRefreshers)if(el.isConnected&&el.dataset.notesKey===key&&$('.reasoning-notes',el)?.value===value){
      savedLocally($('.reasoning-status',el),` · Saved ${new Date(note.t).toLocaleString()}`);
    }
  });
  function flushDrafts(){draftBuffer.flush();notesBuffer.flush();}
  window.addEventListener('pagehide',flushDrafts);
  document.addEventListener('visibilitychange',()=>{if(document.hidden)flushDrafts();});
  const syncLine=$('#sync-state')||document.createElement('p');
  syncLine.id='sync-state';syncLine.setAttribute('role','status');
  // The rail shell has a .rail-bottom to hold it; a shell with neither leaves the line detached (2026-12-04).
  if(!syncLine.isConnected)$('.rail-bottom')?.append(syncLine);
  let syncSequence=0,lastSync=window.StudyServerSync?.state;
  const pendingSaves=new Map();
  function syncMessage(detail){
    return detail?.message||({connecting:'Connecting…',saving:'Saving…',saved:detail?.where==='browser'?'Saved in this browser':'Saved to repository',offline:'Offline: saved in this browser'}[detail?.status])||'Saved in this browser';
  }
  function feedbackLabel(){
    const label=window.StudyServerSync?.adapter?.capabilities?.graderLabel;
    all('.ask-feedback').forEach(b=>text(b,typeof label==='string'&&label.trim()?`Ask ${label.trim()} for feedback`:'Ask for feedback'));
  }
  text(syncLine,syncMessage(window.StudyServerSync?.state));
  function status(message){
    $('#status').textContent=message;
    clearTimeout(statusTimer);
    statusTimer=setTimeout(()=>$('#status').textContent='',6000);
  }
  document.addEventListener('study:sync',e=>{
    syncSequence++;lastSync=e.detail;text(syncLine,syncMessage(e.detail));status(syncMessage(e.detail));feedbackLabel();setTimeout(feedbackLabel,0);
    for(const [el,pending] of pendingSaves){
      if(!el.isConnected){pendingSaves.delete(el);continue;}
      if(e.detail.status==='saved'&&e.detail.where!=='browser'&&syncSequence>pending.sequence){
        // An older in-flight save may finish after this edit. Wait for this store's
        // queued saves too, and leave the browser label if any of them failed.
        store.flush().then(()=>{
          if(pendingSaves.get(el)!==pending||store.status().syncError||lastSync?.status!=='saved'||lastSync?.where==='browser')return;
          if(el.textContent===pending.local)text(el,pending.repository);pendingSaves.delete(el);
        });
      }
    }
  });
  function savedLocally(el,suffix=''){
    const local=(store.status().persistenceError?'Browser storage could not save this change':'Saved in this browser')+suffix;
    text(el,local);pendingSaves.set(el,{sequence:syncSequence,local,repository:'Saved to repository'+suffix});
  }
  function safe(handler){
    return function(...args){
      try{
        const result=handler.apply(this,args);
        if(result?.catch)result.catch(e=>status(e.message));
      }catch(e){
        status(e.message);
      }
    };
  }
  function preview(text){
    return String(text||'').split(/(\$[^$\n]+\$|\\\([\s\S]*?\\\))/g).map(part=>{
      if(part.startsWith('$')&&part.endsWith('$')||part.startsWith('\\(')&&part.endsWith('\\)')){
        try{
          return katex.renderToString(part[0]==='$'?part.slice(1,-1):part.slice(2,-2),{
            strict:'error',throwOnError:true,trust:false,macros:data.math?.macros||{}
          });
        }catch(e){
          return `<span class="math-preview-error" title="${esc(e.message)}">${esc(part)}</span>`;
        }
      }
      return esc(part);
    }).join('');
  }
  // Reading theme (2026-12-04). The head script's window.StudyThemeBoot holds the one rule for a theme the reader has not
  // picked (the course default, or the system setting under theme_default: system); a page built before it keeps the
  // saved theme, else the course default, as its own head script did. A pick writes prefs.themeChosen.
  const themeNames=['black','midnight','ivory','sage','plum','stanford'];
  function resolveTheme(prefs){
    const boot=window.StudyThemeBoot;
    if(typeof boot?.resolve==='function')return boot.resolve(prefs);
    return themeNames.includes(prefs?.theme)?{theme:prefs.theme,source:'chosen'}:{theme:themeNames.includes(data.themeDefault)?data.themeDefault:'black',source:'course'};
  }
  let themeSource=document.documentElement.dataset.themeSource||'course';
  function setTheme(theme,save=true,source=save?'chosen':themeSource){
    if(!themeNames.includes(theme))theme='black';
    themeSource=source;
    document.body.dataset.theme=theme;document.documentElement.dataset.theme=theme;document.documentElement.dataset.themeSource=source;
    // Whichever control the shell has: the rail's select, or a theme menu's radios and its button.
    const select=$('#theme');if(select)select.value=theme;
    for(const radio of all('#theme-menu input[name="theme"]'))radio.checked=radio.value===theme;
    attr($('#theme-button'),'aria-label','Reading theme: '+theme[0].toUpperCase()+theme.slice(1));
    if(save)store.set('prefs',{
      ...(store.get('prefs')||{}),theme,themeChosen:true,t:new Date().toISOString()
    });
    window.dispatchEvent(new CustomEvent('study:theme',{
      detail:theme
    }));
  }
  // Applies the rule to a learner record: on load, after another tab or the server changed prefs, and when the system
  // setting changes while no theme is picked.
  function followTheme(prefs){
    const next=resolveTheme(prefs);
    if(next.theme!==document.body.dataset.theme)setTheme(next.theme,false,next.source);
    else if(next.source!==themeSource){themeSource=next.source;document.documentElement.dataset.themeSource=next.source;}
  }
  {const first=resolveTheme(store.get('prefs'));setTheme(first.theme,false,first.source);}
  $('#theme')?.addEventListener('change',e=>setTheme(e.target.value));
  $('#theme-menu')?.addEventListener('change',e=>{if(e.target.name==='theme')setTheme(e.target.value);});
  // A press on the radio that is already checked (a click on it or its label, or Space, which browsers deliver as a click)
  // fires no change. While the theme shown is not yet a pick (the system setting or the course default) that press picks
  // it, so the theme no longer flips with the system setting (integration fix-up, 2026-12-04). A click on another radio
  // runs before its change, while the page still shows the old theme, so only the change saves it.
  $('#theme-menu')?.addEventListener('click',e=>{
    const radio=e.target;
    if(radio?.name==='theme'&&radio.checked&&radio.value===document.body.dataset.theme&&themeSource!=='chosen')setTheme(radio.value);
  });
  try{
    const scheme=matchMedia('(prefers-color-scheme: dark)'),onScheme=()=>{if(themeSource==='system')followTheme(store.get('prefs'));};
    if(scheme.addEventListener)scheme.addEventListener('change',onScheme);else scheme.addListener?.(onScheme);
  }catch(_){}
  const checkedTheme=theme=>{if(!themeNames.includes(theme))throw new Error('Unknown reading theme: '+theme);return theme;};
  // For tests and the browser harness: choose saves a pick, preview only paints until the next store change.
  window.StudyTheme={get current(){return document.body.dataset.theme;},get source(){return themeSource;},choose:theme=>setTheme(checkedTheme(theme),true),preview:theme=>setTheme(checkedTheme(theme),false)};
  function updateProgress(){
    const items=store.get('items')||{},visited=store.get('progress.visited')||{};
    for(const mod of data.modules||[]){
      const ids=Object.entries(itemIndex).filter(([,v])=>v.module===mod.id).map(([id])=>id);
      const {done,total,state:progress,label:statusLabel}=StudyCapabilityMap.moduleProgress(ids,items,!!visited[mod.id]),label=`${done}/${total} practised`;
      for(const el of all(`[data-progress-module="${mod.id}"]`)){
        attr(el,'data-progress',progress);
        const p=$('.progress-label',el);
        text(p,label);
        const stateLabel=$('.progress-status',el),meter=$('.map-progress',el);
        text(stateLabel,statusLabel);text($('.progress-done',el),done);text($('.progress-total',el),total);
        if(meter){if(meter.max!==Math.max(total,1))meter.max=Math.max(total,1);if(meter.value!==done)meter.value=done;}
      }
    }
    const count=Object.keys(itemIndex).filter(id=>items[id]?.attempts?.length).length;
    text($('#progress'),`${count} practice items explored`);
    const moduleIds=new Set((data.modules||[]).map(m=>m.id)),practised=Object.entries(itemIndex).filter(([id,v])=>moduleIds.has(v.module)&&items[id]?.attempts?.length).length;
    for(const el of all('[data-practised-count]'))text(el,practised);
    const bar=$('.progress-meter i');
    const width=100*count/Math.max(1,Object.keys(itemIndex).length)+'%';
    if(bar&&bar.style.width!==width)bar.style.width=width;
    const due=StudyScheduler.courseDue(store.dueItems(),itemIndex).length;
    for(const el of all('[data-due-count]'))text(el,due);
    const last=store.get('progress.last'),cont=$('#continue');
    const resume=StudyNavigation.resumeHref(last,data.modules);
    if(cont&&resume){attr(cont,'href',resume);text(cont,'Continue where you left off →');}
    for(const link of all('.rail nav a[data-progress-module],#contents nav a[data-progress-module]')){
      const mod=link.dataset.progressModule;attr(link,'href',last?.split('#')[0]===mod&&resume?resume:mod+'.html');
    }
    // The module outline no longer reports practised counts (v3, 2026-12-04); it marks the subsection in view only.
  }
  // The course plan re-renders its detail panel and asks for its progress spans to be filled.
  document.addEventListener('study:progress-refresh',updateProgress);
  let currentSubsection=location.hash.slice(1);
  function markSubsection(id){
    currentSubsection=id;
    for(const li of all('[data-outline-target]')){
      if(li.dataset.outlineTarget===id)attr(li,'aria-current','location');
      else if(li.hasAttribute('aria-current'))li.removeAttribute('aria-current');
    }
  }
  if(data.module&&data.page==='module'){
    store.set(['progress','visited',data.module],new Date().toISOString());
    const position=StudyNavigation.createPositionWriter(value=>store.set('progress.last',value),{initial:store.get('progress.last')});
    position.queue(data.module+(location.hash||''));
    window.addEventListener('hashchange',()=>{position.queue(data.module+location.hash);markSubsection(location.hash.slice(1));});
    window.addEventListener('pagehide',position.flush);
    document.addEventListener('visibilitychange',()=>{if(document.hidden)position.flush();});
    if('IntersectionObserver' in window){
      const observer=new IntersectionObserver(entries=>{
        const first=entries.filter(e=>e.isIntersecting).sort((a,b)=>a.boundingClientRect.top-b.boundingClientRect.top)[0];
        if(first){
          markSubsection(first.target.id);position.queue(data.module+'#'+first.target.id);
        }
      },{
        rootMargin:'-10% 0px -70% 0px'
      });
      all('[data-kind="subsection"]').forEach(el=>observer.observe(el));
    }
  }
  document.addEventListener('click',safe(async e=>{
    const reference=e.target.closest('[data-copy-ref]');
    if(reference&&data.release){await copyReference(reference.dataset.copyRef+' · Release: '+data.release.label);status('Copied');}
    const preset=e.target.closest('[data-preset]');
    if(preset){
      const lab=StudyLab.get(preset.dataset.for);
      if(!lab)throw new Error('This lab is not mounted.');
      lab.ctx.state.applyPreset(preset.dataset.preset);
      const target=document.getElementById(preset.dataset.for);
      (target?.querySelector('.lab-plots')||target?.querySelector('.lab-interactive'))?.scrollIntoView({
        block:'start',behavior:matchMedia('(prefers-reduced-motion: reduce)').matches?'instant':'smooth'
      });
    }
  }));
  function reasoningHTML(item={}){
    return item.notes?`<aside class="saved-reasoning"><p class="eyebrow">Your reasoning · <time datetime="${esc(item.notes.t)}">${esc(new Date(item.notes.t).toLocaleString())}</time></p><div class="notebook-answer">${preview(item.notes.text)}</div></aside>`:'';
  }
  function initReasoning(el,review=false,view){
    if(notesRefreshers.has(el))return;
    const key=el.dataset.notesKey,[collection,id]=key.split(':'),notes=$('.reasoning-notes',el),line=$('.reasoning-status',el);
    if(!notes||!id||!['items','labs'].includes(collection))return;
    const sessionStart=Date.now(),initial=store.get([collection,id,'notes']);
    const isEarlier=note=>note&&(note.t===initial?.t||Date.parse(note.t)<=sessionStart);
    const earlier=review&&typeof initial?.text==='string'&&initial.text.trim()&&isEarlier(initial)?initial:null;
    let signature=null,started=false;
    // A private build's quiz and prediction note sits in a closed details.reasoning-toggle (v3, 2026-12-04): it opens
    // when the note has text, and when review reveals the earlier note; the page never closes it.
    const toggle=el.closest('.reasoning-toggle'),reveal=()=>{if(toggle&&!toggle.open)toggle.open=true;};
    if(review){
      view=document.createElement('div');view.className='review-reasoning';view.hidden=true;el.append(view);
      const card=el.closest('[data-kind]');
      card?.addEventListener('study:review-commit',()=>{
        if(!earlier||!view.hidden)return;
        const details=document.createElement('details');details.className='previous-reasoning';details.open=false;
        details.innerHTML=`<summary>Your earlier reasoning · ${esc(new Date(earlier.t).toLocaleString())}</summary><div class="notebook-answer">${preview(earlier.text)}</div>`;
        view.append(details);view.hidden=false;reveal();
      });
    }
    function restore(){
      const record=store.get([collection,id])||{},next=JSON.stringify(record.notes);
      if(!notesBuffer.has(key)&&next!==signature){
        const current=review&&isEarlier(record.notes)?null:record.notes;
        signature=next;notes.value=current?.text||'';if(notes.value.trim())reveal();
        pendingSaves.delete(line);text(line,current?`Saved ${new Date(current.t).toLocaleString()}`:'');
        if(view&&!review)view.innerHTML=reasoningHTML(record);
      }
    }
    notes.addEventListener('input',()=>{
      pendingSaves.delete(line);text(line,'Saving reasoning…');notesBuffer.queue(key,notes.value);
      // Queue first so the archive's synchronous notification cannot erase this input.
      if(review&&!started){
        started=true;
        if(isEarlier(store.get([collection,id,'notes'])))store.archiveNotes(id);
      }
    });
    notes.addEventListener('blur',()=>{
      if(data.page==='notebook')setTimeout(()=>{notesBuffer.flush(key);notebook();},0);
    });
    notesRefreshers.set(el,restore);restore();
  }
  function appendReasoningEditor(parent,key,label){
    const el=document.createElement('div'),caption=document.createElement('label'),area=document.createElement('textarea'),line=document.createElement('p'),view=document.createElement('div');
    el.className='reasoning-scratchpad';el.dataset.notesKey=key;caption.className='reasoning-label';caption.textContent=label;
    area.className='reasoning-notes';area.rows=2;line.className='reasoning-status';line.setAttribute('role','status');
    view.className='notebook-reasoning';caption.append(area);el.append(view,caption,line);parent.append(el);initReasoning(el,false,view);
  }
  // v3 (2026-12-04): no status line under practice cards; a card's own controls show its state.
  function initPractice(scope=document,review=false){
    all('[data-kind="quiz"],[data-kind="predict"]',scope).forEach(el=>{
      if(el.dataset.initialized)return;
      el.dataset.initialized='true';
      const item=data.items[el.id];
      if(!item||el.classList.contains('practice-invalid'))return;
      const kind=el.dataset.kind,type=item.responseType||'choice',submit=$('.submit-answer',el),feedback=$('.answer-feedback',el),retry=$('.retry',el),explanation=$('.explanation',el),reveal=$('.reveal',el);
      if(explanation)explanation.hidden=true;
      if(reveal)reveal.hidden=true;
      let committed=false,misses=0,restoredAttempt=null,resetStamp=store.get(['items',el.id,'reset','t']);
      const inputs=()=>all('fieldset input,.response',el);
      const keyButton=document.createElement('button');keyButton.type='button';keyButton.className='show-answer';keyButton.textContent='Show the answer';keyButton.hidden=true;feedback.after(keyButton);
      let resetButton;
      if(kind==='predict'){
        resetButton=document.createElement('button');resetButton.type='button';resetButton.className='reset-prediction';resetButton.textContent='Reset this prediction';resetButton.hidden=true;feedback.after(resetButton);
        resetButton.addEventListener('click',safe(()=>{
          if(!committed||!window.confirm('Reset? Your earlier forecast stays in the record.'))return;
          store.resetPrediction(el.id);
        }));
      }
      let currentValue,currentResult;
      let forecastButton,history;
      if(kind==='predict'&&type==='text'){
        forecastButton=document.createElement('button');forecastButton.type='button';forecastButton.className='new-forecast';forecastButton.textContent='Record a new forecast';forecastButton.hidden=true;
        history=document.createElement('details');history.className='forecast-history';history.hidden=true;
        (reveal||feedback).after(forecastButton,history);
        forecastButton.addEventListener('click',()=>{reset();$('.response',el)?.focus();});
      }
      function refreshHistory(){
        if(!history)return;
        const item=store.get(['items',el.id])||{},attempts=item.attempts||[];
        history.innerHTML='<summary>Forecast history</summary>'+attempts.map((a,i)=>`<p class="request-meta">${item.reset&&Date.parse(a.t)<Date.parse(item.reset.t)?'Earlier forecast (reset)':i===0?'Original forecast':'Later forecast'} · ${esc(a.t)}</p><div class="notebook-answer">${preview(a.response)}</div>`).join('');
      }
      function response(){return type==='choice'||type==='multi'?all('fieldset input:checked',el).map(x=>Number(x.value)):$('.response',el).value;}
      function show(value,result,restore=false,force=false){
        currentValue=value;currentResult=result;
        const full=kind==='predict'||StudyPractice.answerVisibility({correct:result.correct,misses,reveal:force});
        feedback.innerHTML=`<p>${result.correct===null?'Prediction saved. Compare your reasoning with the outcome.':result.correct?'Correct.':type==='numeric'?'Not within tolerance.':'Revisit your choice and try again.'}</p>`;
        if(item.choices?.length){
          const selected=(Array.isArray(value)?value:[value]).map(Number);
          const choices=item.choices.filter((c,i)=>full||selected.includes(i));
          feedback.innerHTML+=`<ul>${choices.map(c=>`<li${full&&c.correct?' class="correct"':''}><strong>${c.html||esc(c.text)}</strong>${full&&c.correct?' (correct)':''}${c.whyHTML||c.why?': '+(c.whyHTML||esc(c.why)):''}</li>`).join('')}</ul>`;
        }else if(full&&item.answer!==undefined)feedback.innerHTML+=`<p>Expected: ${esc(item.answer)} ${esc(item.units||'')}${item.tol?` (absolute tolerance ±${esc(item.tol)})`:''}${item.reltol?` (relative tolerance ${esc(item.reltol)})`:''}.</p>`;
        keyButton.hidden=full;
        if(explanation){explanation.hidden=!full;explanation.open=full;}
        if(reveal)reveal.hidden=false;
        if(resetButton)resetButton.hidden=false;
        inputs().forEach(input=>input.disabled=true);submit.disabled=true;
        if(retry)retry.hidden=false;
        committed=true;
        if(restore){
          if(type==='choice'||type==='multi')inputs().forEach(i=>i.checked=(Array.isArray(value)?value:[value]).map(Number).includes(Number(i.value)));
          else $('.response',el).value=value;
        }
        if(forecastButton){forecastButton.hidden=false;history.hidden=false;refreshHistory();}
      }
      keyButton.addEventListener('click',()=>show(currentValue,currentResult,false,true));
      submit.addEventListener('click',safe(()=>{
        if(committed)return;
        const value=response(),result=StudyPractice.grade({...item,type:item.responseType||'text'},value);
        if(!result.valid){text(feedback,result.reason||'Write a prediction first.');return;}
        notesBuffer.flush('items:'+el.id);
        if(result.correct===false)misses++;
        // Set this before notifying subscribers so restoring cannot race this submission.
        committed=true;
        const attempt=store.recordAttempt(el.id,{type:kind,response:value,correct:result.correct});restoredAttempt=attempt.t;
        show(value,result);
        if(review)el.dispatchEvent(new CustomEvent('study:review-commit',{bubbles:true}));
        el.dispatchEvent(new CustomEvent('study:attempt',{bubbles:true}));
      }));
      function reset(){
        committed=false;inputs().forEach(i=>{i.disabled=false;if(i.type==='radio'||i.type==='checkbox')i.checked=false;else i.value='';});
        submit.disabled=false;if(retry)retry.hidden=true;
        keyButton.hidden=true;feedback.replaceChildren();
        if(explanation){explanation.hidden=true;explanation.open=false;}
        if(reveal)reveal.hidden=true;
        if(resetButton)resetButton.hidden=true;
        if(forecastButton){forecastButton.hidden=true;history.hidden=true;}
      }
      retry?.addEventListener('click',reset);
      // Restoring a lesson outcome never fills a review prompt or an in-progress retry.
      const restore=()=>{
        const state=store.get(['items',el.id])||{},attempts=StudyPractice.activeAttempts(state),last=attempts.at(-1);
        if(state.reset?.t!==resetStamp){resetStamp=state.reset?.t;restoredAttempt=null;misses=0;reset();}
        if(last&&!review&&last.t!==restoredAttempt&&!inputs().some(i=>i.type==='radio'||i.type==='checkbox'?i.checked:!!i.value)){
          misses=attempts.filter(a=>a.correct===false).length;restoredAttempt=last.t;show(last.response,{correct:last.correct},true);
        }
      };
      practiceRefreshers.set(el,restore);restore();
    });
    all('[data-kind="exercise"],[data-kind="challenge"]',scope).forEach(el=>{
      if(el.dataset.initialized)return;
      el.dataset.initialized='true';
      const textarea=$('.exercise-answer',el),p=$('.math-preview',el),saveStatus=$('.save-status',el),hints=all('.exercise-hints > .hint',el);
      if(!textarea)return;
      const support=$('.exercise-support',el),stuck=$('.show-anyway',el),rating=$('.self-rating',el);
      const itemState=()=>store.get(['items',el.id])||{};
      let dirty=false,sessionSaved=false,sessionViewed=false,sessionEarly=false,sessionRating=null;
      // "Work on this" (v3, 2026-12-04): the answer, hints, supports and rating sit in details.exercise-work, closed
      // until the reader begins. The page opens it on load once the record shows begun work, when such work arrives
      // later (another tab, the server), and always in review (marked in-review); it never closes it. Only an open by
      // the reader's own click or key on the summary moves focus to the answer. Builds before v3 have no such element.
      const work=$('.exercise-work',el),summary=work&&$(':scope>summary',work);
      const started=()=>StudyPractice.exerciseStarted(itemState(),{id:el.id,feedbackRequests:store.get('feedbackRequests')});
      let begun=!review&&!!work&&started(),readerOpening=false;
      if(work){
        if(review){work.classList.add('in-review');work.open=true;}
        else if(begun)work.open=true;
        summary?.addEventListener('click',()=>{readerOpening=!work.open;});
        work.addEventListener('toggle',()=>{
          if(work.open&&readerOpening)textarea.focus({preventScroll:true});
          readerOpening=false;
        });
      }
      function openOnceBegun(){
        if(review||!work)return;
        const now=started();
        if(now&&!begun&&!work.open)work.open=true;
        begun=now;
      }
      const previous=itemState().attempts?.at(-1)?.response;
      if(review&&previous!=null){
        const old=document.createElement('details');old.className='previous-answer';old.innerHTML='<summary>Your previous answer</summary><div class="notebook-answer">'+preview(previous)+'</div>';
        textarea.closest('label').before(old);
      }
      textarea.value=review?'':itemState().draft?.text||'';
      if(!review&&itemState().draft)text(saveStatus,'Draft restored');
      p.innerHTML=preview(textarea.value);
      function flow(){return StudyPractice.exerciseSession(itemState(),{review,saved:sessionSaved,viewed:sessionViewed,early:sessionEarly,unsupportedChallenge:el.dataset.kind==='challenge'&&!support});}
      function refreshSupport(){
        const state=flow();if(support)support.hidden=!state.supportAvailable;if(stuck)stuck.hidden=state.supportAvailable;rating.hidden=!state.ratingAvailable;
        const selected=review?sessionRating:StudyPractice.lastRating(itemState());
        all('[data-rating]',el).forEach(b=>attr(b,'aria-pressed',Number(b.dataset.rating)===selected));
      }
      textarea.addEventListener('input',()=>{
        dirty=true;p.innerHTML=preview(textarea.value);text(saveStatus,'Saving draft…');pendingSaves.delete(saveStatus);draftBuffer.queue(el.id,textarea.value);
      });
      function viewed(kind){
        if(printState.active)return;
        sessionViewed=true;
        const state=review?{attempts:sessionSaved?[{response:textarea.value}]:[]}:itemState();
        const patch=StudyPractice.viewSupport(state,kind,new Date().toISOString(),{savedOnly:true});
        for(const [key,value] of Object.entries(patch))store.set(['items',el.id,key],value);
        refreshSupport();
      }
      for(const kind of ['rubric','solution']){
        const details=$('.'+kind,el);if(review&&details)details.open=false;
        details?.addEventListener('toggle',()=>{if(details.open)viewed(kind);});
      }
      stuck?.addEventListener('click',()=>{
        sessionEarly=true;viewed('solution');all('.exercise-support > details',el).forEach(d=>d.open=true);
      });
      function save(record=true){
        if(!textarea.value.trim()){text(saveStatus,stuck?'Write a first thought, or use Show solution below.':'Write a first thought before saving.');return false;}
        draftBuffer.cancel(el.id);sessionSaved=true;
        // Keep the typed text through synchronous store notifications.
        dirty=true;
        const result=record?store.saveAnswer(el.id,textarea.value):(store.saveDraft(el.id,textarea.value),null);
        dirty=false;savedLocally(saveStatus);refreshSupport();
        if(review&&record)el.dispatchEvent(new CustomEvent('study:review-commit',{bubbles:true}));
        if(result?.recorded)el.dispatchEvent(new CustomEvent('study:attempt',{bubbles:true}));
        return true;
      }
      $('.save-answer',el).addEventListener('click',safe(()=>save()));
      let count=review?0:Number(itemState().hintsShown)||0;
      hints.forEach((hint,i)=>{hint.hidden=i>=count;if(review)hint.open=false;});
      const hintButton=$('.next-hint',el);hintButton.hidden=!hints.length;hintButton.disabled=count>=hints.length;
      hintButton.addEventListener('click',()=>{
        const h=hints[count++];if(h){h.hidden=false;h.open=true;store.set(['items',el.id,'hintsShown'],count);}hintButton.disabled=count>=hints.length;
      });
      all('.rubric input[data-rubric-index]',el).forEach(check=>{
        const i=check.dataset.rubricIndex;check.checked=!review&&!!store.get(['items',el.id,'rubric',i]);
        check.addEventListener('change',()=>store.set(['items',el.id,'rubric',i],check.checked));
      });
      all('[data-rating]',el).forEach(button=>button.addEventListener('click',()=>{
        if(!save(false))return;
        sessionRating=Number(button.dataset.rating);
        store.recordAttempt(el.id,{type:el.dataset.kind,response:textarea.value,correct:null,selfRating:sessionRating});
        savedLocally(saveStatus);refreshSupport();
        el.dispatchEvent(new CustomEvent('study:attempt',{bubbles:true}));
      }));
      const feedback=document.createElement('div');feedback.className='exercise-feedback';el.append(feedback);
      let feedbackSignature='';
      const refreshFeedback=()=>{
        // Earlier feedback can contain the solution; keep it behind the review attempt.
        feedback.hidden=review&&!sessionSaved;
        const entries=itemState().feedback||[],signature=JSON.stringify(entries);
        if(signature!==feedbackSignature){feedbackSignature=signature;feedback.innerHTML=entries.map(f=>`<div class="callout"><strong>Feedback from ${esc(f.from)}</strong><p>${preview(f.text)}</p></div>`).join('');}
      };
      practiceRefreshers.set(el,()=>{
        if(!review&&!dirty&&!draftBuffer.has(el.id)){
          const value=itemState().draft?.text||'';if(textarea.value!==value){textarea.value=value;p.innerHTML=preview(value);text(saveStatus,'Draft restored');}
        }
        if(!review){
          count=Number(itemState().hintsShown)||0;hints.forEach((h,i)=>h.hidden=i>=count);hintButton.disabled=count>=hints.length;
          all('.rubric input[data-rubric-index]',el).forEach(input=>input.checked=!!store.get(['items',el.id,'rubric',input.dataset.rubricIndex]));
        }
        openOnceBegun();refreshSupport();refreshFeedback();
      });
      refreshSupport();refreshFeedback();
      $('.ask-feedback',el)?.addEventListener('click',safe(async()=>{
        if(!save(false))return;
        const button=$('.ask-feedback',el);button.disabled=true;text(saveStatus,'Requesting feedback…');
        try{
          const result=await store.gradeFeedback(el.id,{prompt:data.items[el.id]?.prompt||el.querySelector('h3')?.textContent||'',rubric:data.items[el.id]?.rubric||'',solution:data.items[el.id]?.solution||'',answer:textarea.value});
          text(saveStatus,result.path==='grader'?'Feedback received from the configured grader.':result.error?'Grader unavailable; feedback request queued with your answer.':'Feedback request queued for a later agent session.');
          status(saveStatus.textContent);refreshFeedback();
        }finally{button.disabled=false;}
      }));
    });
    all('.reasoning-scratchpad',scope).forEach(el=>initReasoning(el,review));
    feedbackLabel();
  }
  async function copyReference(value){
    try{await navigator.clipboard.writeText(value);return;}catch(_){}
    const active=document.activeElement,box=document.createElement('textarea');
    box.value=value;box.setAttribute('aria-label','Reference to copy');
    box.style.cssText='position:fixed;left:-9999px;top:0;opacity:0';document.body.append(box);
    try{box.focus();box.select();if(!document.execCommand('copy'))throw new Error('Could not copy the reference.');}
    finally{box.remove();active?.focus?.({preventScroll:true});}
  }
  if(data.page==='notebook'){
    $('#backup-progress').addEventListener('click',safe(()=>{
      flushDrafts();
      const backup=store.exportState();
      download(data.course+'-progress-'+backup.exported.slice(0,10)+'.json',JSON.stringify(backup,null,2));
      text($('#backup-status'),'Progress backup downloaded.');
    }));
    $('#restore-progress').addEventListener('change',safe(async e=>{
      const file=e.target.files[0];if(!file)return;
      try{
        const backup=JSON.parse(await file.text());flushDrafts();
        const result=store.restoreState(backup);
        const message=`Restored ${result.attempts} attempts; updated ${result.items} items, ${result.labs} labs and ${result.comments} comments. Newer local work is kept.`;
        text($('#backup-status'),message);status(message);notebook();
      }catch(error){text($('#backup-status'),'Restore failed: '+error.message);throw error;}
      finally{e.target.value='';}
    }));
  }
  function download(name,value,type='application/json'){
    const blob=new Blob([value],{
      type
    }),url=URL.createObjectURL(blob),a=document.createElement('a');
    a.href=url;
    a.download=name;
    a.click();
    setTimeout(()=>URL.revokeObjectURL(url),1000);
  }
  function lifecycleText(c){const life=store.commentStatus(c.id);return life.status+(life.request?' in '+life.request:'')+(life.reason?': '+life.reason:'');}
  function answerHTML(id){const a=store.get(['answers',id]);return a?`<div class="question-answer" data-question-id="${esc(id)}"><p class="eyebrow">Your question · Answer</p><p class="request-meta">${esc(a.by)} · ${esc(a.answered)}</p>${a.html||preview(a.body)}</div>`:'';}
  function inlineAnswers(){
    for(const old of all('.inline-question-answer'))old.remove();
    for(const c of store.comments().filter(c=>c.kind==='question'&&store.get(['answers',c.id]))){
      const target=c.targetKind==='course'?(data.page==='index'?document.querySelector('main .reading'):null):document.getElementById(c.targetId);
      if(!target||!target.matches('[data-kind],.equation,main .reading'))continue;
      const note=document.createElement('aside');note.className='inline-question-answer';note.dataset.questionId=c.id;note.innerHTML=`<p>${preview(c.text)}</p>`+answerHTML(c.id);target.append(note);
    }
  }
  function requests(){
    const list=$('#request-list');
    if(!list)return;
    const comments=store.comments();
    list.innerHTML=comments.length?'':'<p>No requests yet. Use Comment beside any passage.</p>';
    for(const c of comments){
      const card=document.createElement('article');
      card.className='request-card';
      card.dataset.status=store.commentStatus(c.id).status;
      card.innerHTML=`<p class="eyebrow">${c.kind==='change'?'Request a course change':'Question'} · ${esc(lifecycleText(c))}</p><h3>${esc(c.targetTitle)}</h3><p class="request-meta">${esc(c.context)}<br>${esc(c.created)} · ${esc(c.revision)}</p><p class="request-text">${esc(c.text)}</p>${c.module?`<a href="${esc(c.module)}.html#${esc(c.targetId)}">Back to context →</a>`:''}${answerHTML(c.id)}${store.commentStatus(c.id).status==='pending'?'<div class="request-actions"><button class="edit-request">Edit</button><button class="withdraw-request">Withdraw</button></div>':''}`;
      list.append(card);
      $('.withdraw-request',card)?.addEventListener('click',safe(()=>{
        store.withdrawComment(c.id);
        requests();
        status('Request withdrawn; its record is retained.');
      }));
      $('.edit-request',card)?.addEventListener('click',()=>{
        const p=$('.request-text',card),textarea=document.createElement('textarea');
        textarea.value=c.text;
        textarea.setAttribute('aria-label','Edit request');
        p.replaceWith(textarea);
        const actions=$('.request-actions',card);
        actions.innerHTML='<button class="save-request">Save edit</button><button class="cancel-edit">Cancel</button>';
        $('.save-request',actions).addEventListener('click',safe(()=>{
          store.updateComment(c.id,{
            text:textarea.value
          });
          requests();
        }));
        $('.cancel-edit',actions).addEventListener('click',requests);
        textarea.focus();
      });
    }
    $('#request-count').textContent=`${comments.filter(c=>store.commentStatus(c.id).status==='pending').length} pending · ${comments.length} total`;
  }
  if(data.page==='requests'){
    requests();
    $('#export-requests').addEventListener('click',()=>download(data.course+'-requests.json',JSON.stringify({
      schema_version:1,course:data.course,exported:new Date().toISOString(),comments:store.comments(),feedbackRequests:store.get('feedbackRequests')||{}
    },null,2)));
    $('#copy-requests').addEventListener('click',safe(async()=>{
      const text=store.comments().map(c=>`[${c.id}] ${c.kind} · ${lifecycleText(c)}\n${c.context}\nRevision: ${c.revision}\n${c.text}`).join('\n\n');
      try{
        await navigator.clipboard.writeText(text);
        status('Requests copied.');
      }catch(_){
        const box=$('#request-copy');
        box.hidden=false;
        box.value=text;
        box.focus();
        box.select();
        status('Select and copy the text shown below.');
      }
    }));
    $('#import-requests').addEventListener('change',safe(async e=>{
      const file=e.target.files[0];
      if(!file)return;
      const count=store.importComments(JSON.parse(await file.text()));
      requests();
      status(`Imported ${count} requests.`);
      e.target.value='';
    }));
  }
  function notebook(){
    const list=$('#notebook-list');
    if(!list||$('.reasoning-notes:focus',list))return;
    const items=store.get('items')||{};
    // A release lists only its own labs' notes; without the course index the notes keep their ids and lose their links.
    const targets=courseIndex.data?.targets||data.targets;
    // Pages no longer draw exercise scratch work or experiment notes, nor a release's quiz note (v3, 2026-12-04): the
    // notebook keeps an editor for those only where a note already holds text. A private quiz note keeps its editor.
    const hasText=notes=>typeof notes?.text==='string'&&!!notes.text.trim();
    const labs=Object.entries(store.get('labs')||{}).filter(([id,lab])=>hasText(lab.notes)&&(!data.release||!targets||targets[id]));
    // Note content refreshes in place, preserving focus, selections and context links.
    // Only changes to the surrounding record require rebuilding the notebook.
    const visibleItems=Object.entries(items).filter(([,item])=>item.draft||item.notes||item.notesArchive?.length||item.attempts?.length||item.feedback?.length);
    const signature=JSON.stringify([visibleItems.map(([id,{notes,updated,...item}])=>[id,item,hasText(notes)]),labs.map(([id])=>id),store.get('comments'),store.get('answers'),store.get('commentLifecycle')]);
    if(signature===notebook.signature)return;
    notebook.signature=signature;
    list.replaceChildren();
    const weak=StudyPractice.weakSpots(items,itemIndex),weakSection=document.createElement('section');
    weakSection.className='weak-spots';weakSection.innerHTML='<h2>Weak spots</h2>'+(weak.length?'<ul>'+weak.map(item=>`<li><a href="${esc(item.module)}.html#${esc(item.id)}">${esc(item.title||item.id)}</a><p>${esc(item.reason)} · ${esc(item.due)}</p></li>`).join('')+'</ul>':'<p>No weak spots recorded yet.</p>');
    list.append(weakSection);
    for(const mod of data.modules){
      const section=document.createElement('section');
      section.innerHTML=`<h2>${esc(mod.title)}</h2>`;
      let n=0;
      for(const [id,item] of Object.entries(items).filter(([id,x])=>(itemIndex[id]?.module||x.module)===mod.id&&(!data.release||itemIndex[id]))){
        if(!item.draft&&!item.notes&&!item.notesArchive?.length&&!item.attempts?.length&&!item.feedback?.length)continue;
        n++;
        const node=document.createElement('article');
        node.className='notebook-entry';
        const info=itemIndex[id]||{};
        const renderAttempts=attempts=>attempts.map(a=>`<details><summary>${esc(new Date(a.t).toLocaleString())} · ${a.selfRating!=null?['Again','Hard','Good','Easy'][a.selfRating]:a.correct===true?'Correct':a.correct===false?'Revisit':'Saved'}</summary><div class="notebook-answer">${preview(Array.isArray(a.response)?a.response.map(i=>'Option '+(Number(i)+1)).join('; '):a.response)}</div><small>${esc(a.revision)}</small></details>`).join('');
        const archived=StudyPractice.notebookAttempts(item,{archived:true});
        node.innerHTML=`<h3><a href="${esc(mod.id)}.html#${esc(id)}">${esc(info.title||id)}</a></h3>${item.draft?`<p class="eyebrow">Saved answer</p><div class="notebook-answer">${preview(item.draft.text)}</div>`:''}${renderAttempts(StudyPractice.notebookAttempts(item))}${archived.length?`<details class="archived-forecasts"><summary>Earlier forecasts (reset)</summary>${renderAttempts(archived)}</details>`:''}${(item.feedback||[]).map(f=>`<div class="callout"><strong>Feedback from ${esc(f.from)}</strong><p>${preview(f.text)}</p><time>${esc(f.t)}</time></div>`).join('')}`;
        const exercise=['exercise','challenge'].includes(info.type||item.type);
        if(hasText(item.notes)||!exercise&&!data.release)appendReasoningEditor(node,'items:'+id,exercise?'Scratch work (kept apart from your answer; never sent for feedback)':'Your reasoning');
        if(item.notesArchive?.length){
          const archive=document.createElement('details');archive.className='archived-reasoning';archive.open=false;
          archive.innerHTML='<summary>Earlier reasoning</summary>'+item.notesArchive.map(notes=>reasoningHTML({notes})).join('');node.append(archive);
        }
        section.append(node);
      }
      for(const q of store.comments().filter(q=>q.kind==='question'&&q.module===mod.id)){
        n++;
        const node=document.createElement('article');
        node.className='notebook-entry';
        node.innerHTML=`<p class="eyebrow">Question · ${esc(lifecycleText(q))}</p><h3>${esc(q.targetTitle)}</h3><p class="notebook-answer">${preview(q.text)}</p>${answerHTML(q.id)}`;
        section.append(node);
      }
      if(n)list.append(section);
    }
    if(labs.length){
      const section=document.createElement('section');section.className='lab-notes-list';section.innerHTML='<h2>Lab notes</h2>';
      for(const [id,lab] of labs){
        const info=targets?.[id]||{},node=document.createElement('article');node.className='notebook-entry lab-note';
        node.innerHTML=`<h3>${info.module?`<a href="${esc(info.module)}.html#${esc(id)}">${esc(info.title||id)}</a>`:esc(info.title||id)}</h3>`;
        appendReasoningEditor(node,'labs:'+id,'Your notes on this experiment');section.append(node);
      }
      list.append(section);
    }
    for(const q of store.comments().filter(q=>q.kind==='question'&&!q.module)){const node=document.createElement('article');node.className='notebook-entry';node.innerHTML=`<h2>Course question</h2><p>${preview(q.text)}</p>${answerHTML(q.id)}`;list.append(node);}
    if(list.children.length===1)list.insertAdjacentHTML('beforeend','<p>Your saved answers, ratings, questions, and received feedback will appear here.</p>');
  }
  if(data.page==='notebook')notebook();
  // The notebook includes the course index eagerly; if that script failed, try once more and redraw with titles.
  if(data.page==='notebook'&&!courseIndex.data)courseIndex.load(index=>{if(index){adoptCourseIndex(index);notebook.signature=null;notebook();}});
  if(data.page==='review'){
    const shown=Object.create(null),stage=$('#review-stage');
    let queue=[],current=null,done=0,completedCurrent=false,transitioning=false;
    const recompute=()=>queue=StudyScheduler.reviewQueue(store.dueItems(),itemIndex,shown);
    function finish(){
      const upcoming=StudyScheduler.nextDue(store.get('items')||{},itemIndex),resume=StudyNavigation.resumeHref(store.get('progress.last'),data.modules);
      const skipped=StudyScheduler.courseDue(store.dueItems(),itemIndex).length;
      const message=`<p>${done} ${done===1?'item':'items'} done this session.${skipped?' Some items remain due for a later session.':' You are up to date for this session.'}</p><p>${upcoming?'Next review '+esc(StudyPractice.dueText(upcoming.due)):'No future reviews scheduled.'}</p><p>${resume?`<a href="${esc(resume)}">Continue where you left off →</a> · `:''}<a href="index.html">Course map →</a></p>`;
      if(stage.innerHTML!==message)stage.innerHTML=message;
      text($('#review-position'),`${done} done`);$('#review-next').hidden=true;
    }
    function next(){
      transitioning=true;
      try{
        flushDrafts();recompute();current=queue.shift()||null;completedCurrent=false;
        if(!current){finish();return;}
        const id=current.itemId,item=data.items[id],again=!!shown[id];shown[id]={due:current.due};
        const last=StudyPractice.activeAttempts(store.get(['items',id])).at(-1);
        const reason=again?`<p class="review-again">Due again: ${last?.correct===false?'answered wrong':last?.selfRating===0?'rated Again':'last answered'} ${esc(StudyPractice.dateText(last?.t).replace('10 min ago','10 minutes ago'))}</p>`:'';
        stage.innerHTML=`<p class="review-context"><a href="${esc(item.module)}.html#${esc(id)}">${esc(data.modules.find(m=>m.id===item.module)?.title)} → ${esc(item.title)}</a></p>`+reason+item.html;
        initPractice(stage,true);text($('#review-position'),`${done} done · ${queue.length+1} due`);
        $('#review-next').hidden=false;text($('#review-next'),'Skip for now');
      }finally{transitioning=false;}
    }
    refreshReview=()=>{
      if(transitioning)return;
      recompute();
      // Do not replace the current prompt while the learner is writing or reading feedback.
      if(!current){if(queue.length)next();else finish();}
      else text($('#review-position'),`${done} done · ${queue.filter(x=>x.itemId!==current.itemId).length} remaining`);
    };
    stage.addEventListener('study:attempt',()=>{
      if(!completedCurrent){done++;completedCurrent=true;}
      recompute();text($('#review-next'),'Next item →');refreshReview();
    });
    $('#review-next').addEventListener('click',()=>{current=null;next();});
    next();
  }
  initPractice();
  all('.model-card-toggle').forEach(button=>{
    const lab=button.closest('[data-kind="lab"]'),body=document.getElementById(button.getAttribute('aria-controls'));
    const apply=collapsed=>{if(body.hidden!==collapsed)body.hidden=collapsed;text(button,collapsed?'Expand model card':'Collapse model card');attr(button,'aria-expanded',!collapsed);};
    const restore=()=>{const stored=store.get(['labs',lab.id,'cardCollapsed']);apply(typeof stored==='boolean'?stored:true);};  // cards start collapsed (directive of 2026-11-15); an expansion is remembered per lab element
    restore();
    practiceRefreshers.set(lab,restore);
    button.addEventListener('click',()=>{
      const collapsed=!body.hidden;
      store.set(['labs',lab.id],{...(store.get(['labs',lab.id])||{}),cardCollapsed:collapsed,t:new Date().toISOString()});
      apply(collapsed);
      document.dispatchEvent(new Event('study:layout'));
    });
  });
  all('[data-kind="media"]').forEach(el=>{
    const player=$('video,audio',el),speed=$('.media-speed',el);
    speed?.addEventListener('change',()=>player.playbackRate=Number(speed.value));
    all('track[data-vtt]',el).forEach(track=>{const url=URL.createObjectURL(new Blob([track.dataset.vtt],{type:'text/vtt'}));track.src=url;track.addEventListener('load',()=>track.track.mode='showing',{once:true});window.addEventListener('pagehide',()=>URL.revokeObjectURL(url),{once:true});});
  });
  StudyLab.mountAll();
  // Labs are never gated: a lab is usable before, without or after its prediction (directive of 2026-11-15).
  window.StudyEquationLayout=StudyEquations.install(document);
  // Inline SVG figures scroll inside their wrapper on narrow screens; make that region focusable and announced.
  (function installFigureScrollers(){
    const wraps=[...document.querySelectorAll('.figure-scroll')];if(!wraps.length)return;
    const edge=w=>{w.dataset.scrollEnd=String(w.scrollLeft+w.clientWidth>=w.scrollWidth-2);};
    const fit=w=>{
      if(!w.getClientRects().length)return;
      const overflow=w.scrollWidth>w.clientWidth+2,cue=w.nextElementSibling;
      if(cue&&cue.classList.contains('figure-scroll-cue'))cue.hidden=!overflow;
      if(overflow){w.tabIndex=0;w.setAttribute('role','region');w.setAttribute('aria-label',`Figure: ${w.dataset.label||''}. Use left and right arrow keys to scroll.`);}
      else{w.removeAttribute('tabindex');w.removeAttribute('role');w.removeAttribute('aria-label');}
      edge(w);
    };
    for(const w of wraps){
      w.addEventListener('scroll',()=>edge(w),{passive:true});
      w.addEventListener('keydown',e=>{const moves={ArrowLeft:-80,ArrowRight:80,Home:-w.scrollWidth,End:w.scrollWidth};if(w.tabIndex===0&&e.key in moves){e.preventDefault();w.scrollLeft+=moves[e.key];}});
    }
    const all=()=>wraps.forEach(fit);
    if(window.ResizeObserver){const ro=new ResizeObserver(all);wraps.forEach(w=>ro.observe(w));}
    window.addEventListener('resize',all);document.addEventListener('toggle',all,true);document.addEventListener('study:layout',all);
    all();
  })();
  // Figure generators fix each label's width with textLength for one system font; lengthAdjust then stretches or
  // squeezes the reader's own glyphs to that width. Set labels at natural advances, shrink a label uniformly only
  // when it would overrun its budget, and re-seat a superscript whose dx undoes the budget of the subscript before it.
  window.StudyFigureText=(function installFigureText(){
    const scaled=(value,k)=>value.trim().split(/[\s,]+/).map(v=>+(parseFloat(v)*k).toFixed(3)).join(' ');
    const fit=svg=>{
      if(svg.dataset.textFit)return true;
      const runs=[...svg.querySelectorAll('[textLength]')].filter(e=>!e.closest('defs,clipPath,mask,pattern,marker'));
      if(!runs.length){svg.dataset.textFit='none';return true;}
      const budget=new Map(runs.map(e=>[e,parseFloat(e.getAttribute('textLength'))||0]));
      runs.forEach(e=>e.removeAttribute('textLength'));
      const natural=new Map(runs.map(e=>[e,e.getComputedTextLength()]));
      // Not laid out yet (a closed panel, say): keep the budgets and try again when it shows.
      if(runs.some(e=>!(natural.get(e)>0)&&e.textContent.trim())){runs.forEach(e=>e.setAttribute('textLength',budget.get(e)));return false;}
      const stacks=[],shrunk=[];
      const shrink=(text,k)=>{
        if(!text.hasAttribute('font-size'))text.setAttribute('font-size',parseFloat(getComputedStyle(text).fontSize));
        for(const e of [text,...text.querySelectorAll('tspan')]){
          for(const a of ['font-size','dx','dy'])if(e.hasAttribute(a))e.setAttribute(a,scaled(e.getAttribute(a),k));
          if(e.style.fontSize)e.style.fontSize=parseFloat(e.style.fontSize)*k+'px';
        }
        text.dataset.textScale=+((parseFloat(text.dataset.textScale)||1)*k).toFixed(3);
      };
      for(const text of new Set(runs.map(e=>e.closest('text')||e))){
        const own=runs.filter(e=>e===text||text.contains(e)),outer=own.filter(e=>!own.some(o=>o!==e&&o.contains(e)));
        const want=outer.reduce((n,e)=>n+budget.get(e),0),have=outer.reduce((n,e)=>n+natural.get(e),0),k=have>want*1.01?want/have:1;
        const spans=[...text.children].filter(e=>e.localName==='tspan');
        spans.forEach((e,i)=>{
          const sub=spans[i-1],dx=parseFloat(e.getAttribute('dx')),next=spans[i+1];
          if(sub&&budget.has(sub)&&dx<0&&Math.abs(dx+budget.get(sub))<.01)
            stacks.push({sub,sup:e,next,text,rest:next?(parseFloat(next.getAttribute('dx'))||0)-Math.max(0,budget.get(sub)-(budget.get(e)||0)):0});
        });
        if(k<1){shrink(text,k);shrunk.push({text,outer,want});}
      }
      // Optical sizes widen small glyphs, so one proportional step can leave a label slightly long.
      const again=shrunk.map(g=>g.outer.reduce((n,e)=>n+e.getComputedTextLength(),0));
      shrunk.forEach((g,i)=>{if(again[i]>g.want*1.005)shrink(g.text,g.want/again[i]);});
      const widths=stacks.map(s=>[s.sub.getComputedTextLength(),s.sup.getComputedTextLength()]);
      stacks.forEach((s,i)=>{const [w,v]=widths[i];s.sup.dataset.textStack='';s.sup.setAttribute('dx',+(-w).toFixed(3));if(s.next)s.next.setAttribute('dx',+(Math.max(0,w-v)+s.rest*(parseFloat(s.text.dataset.textScale)||1)).toFixed(3));});
      runs.forEach(e=>{e.dataset.textBudget=budget.get(e);});
      svg.dataset.textFit='fitted';return true;
    };
    const watched=new WeakSet();
    const io=window.IntersectionObserver?new IntersectionObserver(entries=>{for(const x of entries)if(x.isIntersecting&&fit(x.target))io.unobserve(x.target);},{rootMargin:'1200px 0px'}):null;
    const scan=()=>{for(const svg of document.querySelectorAll('.figure-scroll>svg:not([data-text-fit])'))if(!watched.has(svg)){watched.add(svg);if(io)io.observe(svg);else fit(svg);}};
    // A panel that opens re-enters the observer; review items arrive after load.
    document.addEventListener('toggle',()=>{for(const svg of document.querySelectorAll('.figure-scroll>svg:not([data-text-fit])'))if(io){io.unobserve(svg);io.observe(svg);}},true);
    let queued=false;
    if(window.MutationObserver)new MutationObserver(records=>{
      if(queued||!records.some(r=>[...r.addedNodes].some(n=>n.nodeType===1&&!(n instanceof SVGElement))))return;
      queued=true;requestAnimationFrame(()=>{queued=false;scan();});
    }).observe(document.body,{childList:true,subtree:true});
    scan();
    return {fit,fitAll:()=>[...document.querySelectorAll('.figure-scroll>svg')].filter(s=>s.getClientRects().length).map(fit).filter(Boolean).length};
  })();
  async function followHash(){
    let id;try{id=decodeURIComponent(location.hash.slice(1));}catch{return;}
    const target=document.getElementById(id);if(!target)return;
    StudyNavigation.openAncestors(target,{onModel(body){
      const lab=body.closest('[data-kind="lab"]');if(!lab)return;
      const button=lab.querySelector('.model-card-toggle');button.setAttribute('aria-expanded','true');button.textContent='Collapse model card';
      store.set(['labs',lab.id],{...(store.get(['labs',lab.id])||{}),cardCollapsed:false,t:new Date().toISOString()});
    },onHint(hint){const exercise=hint.closest('[data-kind="exercise"],[data-kind="challenge"]');if(exercise){const count=all('.exercise-hints > .hint',exercise).indexOf(hint)+1;store.set(['items',exercise.id,'hintsShown'],Math.max(count,store.get(['items',exercise.id,'hintsShown'])||0));}}});
    document.dispatchEvent(new Event('study:layout'));await document.fonts.ready;await new Promise(r=>requestAnimationFrame(r));target.scrollIntoView({block:'start',behavior:'instant'});
  }
  window.addEventListener('hashchange',safe(followHash));
  document.addEventListener('click',e=>{const a=e.target.closest('a[href]');if(a){const url=new URL(a.href,location.href);if(url.pathname===location.pathname&&url.hash===location.hash)followHash();}});
  followHash();inlineAnswers();
  markSubsection(currentSubsection);
  // The v3 shell (2026-12-04): a modal Contents drawer and a reading theme menu in the top bar. The rail shell has
  // neither, and this does nothing there.
  (function installShellControls(){
    const drawer=$('#contents'),opener=$('#contents-open');
    if(drawer&&opener&&typeof drawer.showModal==='function'){
      opener.addEventListener('click',()=>{
        if(drawer.open)return;
        drawer.showModal();attr(opener,'aria-expanded',true);
        // The shell's autofocus puts focus on the current page's link; centre it in a long module list.
        const current=$('a[aria-current="page"]',drawer);
        if(current){if(document.activeElement!==current)current.focus({preventScroll:true});current.scrollIntoView?.({block:'center',inline:'nearest'});}
      });
      $('.drawer-close',drawer)?.addEventListener('click',()=>drawer.close());
      drawer.addEventListener('click',e=>{
        // The backdrop: a click on the dialog element itself, outside its box.
        if(e.target===drawer){
          const box=drawer.getBoundingClientRect();
          if(e.clientX<box.left||e.clientX>box.right||e.clientY<box.top||e.clientY>box.bottom)drawer.close();
          return;
        }
        // A link that stays on this page (a module link resuming in this module, say) closes the drawer to show it.
        const link=e.target.closest?.('a[href]');
        if(link&&!link.target&&new URL(link.href,location.href).pathname===location.pathname)drawer.close();
      });
      drawer.addEventListener('close',()=>{
        attr(opener,'aria-expanded',false);
        // Escape, Close and the backdrop return focus to the button; Jump hands it to its own dialog instead.
        if(!$('dialog[open]'))opener.focus({preventScroll:true});
      });
    }
    const menu=$('#theme-menu'),button=$('#theme-button');
    if(!menu||!button)return;
    const checked=()=>$('input[name="theme"]:checked',menu)||$('input[name="theme"]',menu);
    const opened=()=>{attr(button,'aria-expanded',true);checked()?.focus({preventScroll:true});};
    let escaped=false;
    if(typeof menu.togglePopover==='function'){
      // The button's popovertarget opens and closes the menu; Escape and a click outside dismiss it natively.
      menu.addEventListener('keydown',e=>{if(e.key==='Escape')escaped=true;});
      menu.addEventListener('toggle',e=>{
        if((e.newState||(menu.matches(':popover-open')?'open':'closed'))==='open')opened();
        else{
          attr(button,'aria-expanded',false);
          if(escaped||menu.contains(document.activeElement))button.focus({preventScroll:true});
        }
        escaped=false;
      });
      return;
    }
    // Without the Popover API the menu is an ordinary element: hidden until the button opens it, closed by the button,
    // Escape or a press outside.
    menu.hidden=true;
    const close=refocus=>{
      if(menu.hidden)return;
      menu.hidden=true;attr(button,'aria-expanded',false);
      if(refocus)button.focus({preventScroll:true});
    };
    button.addEventListener('click',()=>{if(menu.hidden){menu.hidden=false;opened();}else close(false);});
    document.addEventListener('keydown',e=>{if(e.key==='Escape'&&!menu.hidden){e.preventDefault();close(true);}});
    document.addEventListener('pointerdown',e=>{if(!menu.hidden&&!menu.contains(e.target)&&!button.contains(e.target))close(false);});
  })();
  // The release Comment button (design plan section 8). A press opens the reader's mail app on a message whose subject
  // names the course and the section in view, and opens a panel with the address, the subject and an "Open in mail app"
  // link, because a missing mail client cannot be detected. The page data carries the address as {u,d}, the local part
  // and the domain each reversed; they are joined here, on a press, and the address reaches the page only then.
  (function installReaderComment(){
    const button=$('#reader-comment'),panel=$('#reader-comment-panel'),parts=data.comment;
    if(!button||!panel)return;
    if(!parts||typeof parts.u!=='string'||typeof parts.d!=='string'||!parts.u||!parts.d){button.hidden=true;return;}
    const field=name=>$(`[data-reader-field="${name}"]`,panel),native=typeof panel.togglePopover==='function';
    const isOpen=()=>{if(native)try{return panel.matches(':popover-open');}catch(_){}return !panel.hidden;};
    // Titles are cut to 160 characters, so the body stays under 1500 and the link under about 2000.
    const clip=(value,n=160)=>{const chars=[...String(value??'').replace(/\s+/g,' ').trim()];return chars.length>n?chars.slice(0,n-1).join('')+'…':chars.join('');};
    // The section in view: the last subsection whose top has passed the reading line 30% down the window (the lower edge
    // of the band the outline observer watches); none above the first. Without layout the outline's tracked one stands in.
    function sectionInView(){
      const sections=all('[data-kind="subsection"][id]');
      if(!sections.length)return null;
      const boxes=sections.map(el=>el.getBoundingClientRect());
      if(boxes.every(box=>!box.height)){const el=currentSubsection&&document.getElementById(currentSubsection);return el?.closest?.('[data-kind="subsection"][id]')||null;}
      let found=null;
      boxes.forEach((box,i)=>{if(box.top<=window.innerHeight*0.3)found=sections[i];});
      return found;
    }
    function compose(){
      const module=data.page==='module'?data.modules?.find(m=>m.id===data.module):null,section=sectionInView();
      // A course page is named by its own Contents link (Course map, Review, Conventions, ...).
      const page=module?`${module.number} · ${module.title}`:($('#contents a[aria-current="page"]')?.textContent||data.page||'').trim();
      const outline=section&&all('[data-outline-target]').find(li=>li.dataset.outlineTarget===section.id)?.querySelector('a')?.textContent.trim();
      const sectionName=section?(outline?'§'+outline:section.dataset.title||section.id):'';
      const where=module?(section?sectionName:'Module '+page):(section?page+' · '+sectionName:page);
      const address=[...parts.u].reverse().join('')+'@'+[...parts.d].reverse().join('');
      const subject=`[${clip(data.courseTitle).toUpperCase()} COURSE COMMENT] ${clip(where)}`;
      const lines=[(module?'Module: ':'Page: ')+clip(page)];
      if(section)lines.push('Section: '+clip(sectionName),'Section id: '+clip(section.id));
      lines.push('Link: '+clip(location.href.split('#')[0]+(section?'#'+section.id:''),500),'Release: '+(data.release?.label||''));
      const body=lines.join('\r\n')+'\r\n\r\n';
      return {address,subject,body,href:`mailto:${address}?subject=${encodeURIComponent(subject)}&body=${encodeURIComponent(body)}`};
    }
    let message=null;
    const opened=()=>{attr(button,'aria-expanded',true);$('.reader-comment-copy',panel)?.focus({preventScroll:true});};
    function hide(refocus){
      if(!isOpen())return;
      if(native)panel.hidePopover();else panel.hidden=true;
      attr(button,'aria-expanded',false);
      if(refocus)button.focus({preventScroll:true});
    }
    // This listener runs before the popover invoker (or the fallback below) toggles the panel: a press on a closed panel
    // composes the message for the section in view and follows the panel's own mailto link; a press on an open one only
    // closes it.
    button.addEventListener('click',()=>{
      if(isOpen())return;
      message=compose();
      text(field('address'),message.address);text(field('subject'),message.subject);
      const link=field('mailto');
      link.setAttribute('href',message.href);link.click();
    });
    panel.addEventListener('click',safe(async e=>{
      const copy=e.target.closest?.('[data-reader-copy]');
      if(!copy||!message)return;
      await copyReference(message[copy.dataset.readerCopy]);status(`Copied the ${copy.dataset.readerCopy}`);
    }));
    // Escape closes the panel and returns focus to the button, whether focus is in the panel or not, in either mode.
    document.addEventListener('keydown',e=>{if(e.key==='Escape'&&isOpen()){e.preventDefault();hide(true);}});
    if(native){
      panel.addEventListener('toggle',e=>{
        if((e.newState||(isOpen()?'open':'closed'))==='open')opened();
        else{attr(button,'aria-expanded',false);if(panel.contains(document.activeElement))button.focus({preventScroll:true});}
      });
      return;
    }
    // Without the Popover API the panel is an ordinary element: hidden until the button opens it, closed by the button,
    // Escape or a press outside.
    panel.hidden=true;
    button.addEventListener('click',()=>{if(panel.hidden){panel.hidden=false;opened();}else hide(false);});
    document.addEventListener('pointerdown',e=>{if(!panel.hidden&&!panel.contains(e.target)&&!button.contains(e.target))hide(false);});
  })();
  const symbolFilter=$('#symbol-filter');
  symbolFilter?.addEventListener('input',()=>{
    const query=symbolFilter.value.toLowerCase().replace(/\s+/g,' ').trim();
    for(const row of all('[data-symbol-row]'))row.hidden=!(row.dataset.symbolText||'').replace(/\s+/g,' ').includes(query);
  });
  (function installShortcuts(){
    // A shell may draw the Jump button itself; the rail shell gets one appended to its page links (2026-12-04).
    let jump=$('#jump-to');
    if(!jump){jump=document.createElement('button');jump.type='button';jump.id='jump-to';jump.textContent='Jump to…';$('.rail-secondary')?.append(jump);}
    const palette=document.createElement('dialog');palette.id='jump-dialog';palette.setAttribute('aria-labelledby','jump-title');
    palette.innerHTML='<h2 id="jump-title">Jump to…</h2><label>Find a passage, equation, or practice item<input id="jump-search" type="search" autocomplete="off"></label><div id="jump-results"></div><form method="dialog"><button>Close</button></form>';
    const help=document.createElement('dialog');help.id='shortcuts-dialog';help.setAttribute('aria-labelledby','shortcuts-title');
    help.innerHTML='<h2 id="shortcuts-title">Keyboard shortcuts</h2><dl><dt>/</dt><dd>Search and jump to course content. Enter opens the first result; Tab moves through links.</dd><dt>j / k</dt><dd>Next / previous subsection in this lesson.</dd><dt>[ / ]</dt><dd>Previous / next module.</dd><dt>n</dt><dd>Next review item (or skip the current one).</dd><dt>?</dt><dd>Show these shortcuts.</dd><dt>Escape</dt><dd>Close a dialog.</dd></dl><p>Shortcuts pause while you type in an input, text area, or editable content.</p><form method="dialog"><button>Close</button></form>';
    document.body.append(palette,help);
    const input=$('#jump-search',palette),results=$('#jump-results',palette);
    // Until the course index arrives (or if it cannot), the palette searches this page's own elements and titled items.
    let localTargets=null;
    const pageTargets=()=>localTargets||=Object.fromEntries(all('[id][data-kind][data-title]').map(el=>[el.id,{type:el.dataset.kind,module:el.dataset.module||data.module,title:el.dataset.title}]));
    function search(){
      const index=courseIndex.data,whole=index?.targets||data.targets,titled=Object.fromEntries(Object.entries(itemIndex).filter(([,info])=>info.title));
      const groups=StudyNavigation.jumpResults(whole||pageTargets(),titled,data.modules,input.value);
      const note=whole?'':`<p class="muted jump-note">${courseIndex.status==='failed'?'The course index could not be loaded; showing this page only.':'Loading the whole course…'}</p>`;
      results.innerHTML=note+(groups.length?groups.map(group=>`<section><h3>${esc(group.title)}</h3><ul>${group.results.map(r=>`<li><a href="${esc(r.href)}">${esc(r.title)} <small>${esc(r.id)}</small></a></li>`).join('')}</ul></section>`).join(''):'<p>No matching targets.</p>');
    }
    // The v3 Jump button sits in the Contents drawer (2026-12-04): the drawer closes first, and when the palette
    // closes with nothing else focused, focus returns to the Contents button.
    let returnFocus=null;
    function open(){
      if(!courseIndex.data&&!data.targets)courseIndex.load(()=>{if(palette.open)search();});
      const drawer=$('#contents');
      if(drawer?.open){drawer.close();returnFocus=$('#contents-open');}
      search();palette.showModal();input.focus();input.select();
    }
    palette.addEventListener('close',()=>{
      const target=returnFocus;returnFocus=null;
      if(target&&!$('dialog[open]')&&(!document.activeElement||document.activeElement===document.body))target.focus({preventScroll:true});
    });
    // The theme menu and the release Comment panel are popovers, not dialogs; shortcuts also wait while one is open.
    function menuOpen(){
      return [['#theme-menu','#theme-button'],['#reader-comment-panel','#reader-comment']].some(([popover,opener])=>{
        try{if($(popover)?.matches?.(':popover-open'))return true;}catch(_){}
        return $(opener)?.getAttribute?.('aria-expanded')==='true';
      });
    }
    jump.addEventListener('click',open);input.addEventListener('input',search);
    input.addEventListener('keydown',e=>{if(e.key==='Enter'){e.preventDefault();$('a',results)?.click();}else if(e.key==='Escape'){e.preventDefault();palette.close();}});
    results.addEventListener('click',e=>{
      const link=e.target.closest('a');if(!link)return;
      palette.close();const url=new URL(link.href,location.href);
      if(url.pathname===location.pathname){e.preventDefault();if(location.hash===url.hash)followHash();else location.hash=url.hash;}
    });
    document.addEventListener('keydown',e=>{
      if(e.defaultPrevented||e.altKey||e.ctrlKey||e.metaKey||StudyNavigation.isTyping(e.target)||$('dialog[open]')||menuOpen())return;
      if(e.key==='/'){e.preventDefault();open();}
      else if(e.key==='?'){e.preventDefault();help.showModal();}
      else if(e.key==='n'&&data.page==='review'&&!$('#review-next').hidden){e.preventDefault();$('#review-next').click();}
      else if((e.key==='j'||e.key==='k')&&data.page==='module'){
        const sections=all('[data-kind="subsection"]'),index=sections.findIndex(s=>s.id===currentSubsection);
        const next=sections[index<0?0:Math.max(0,Math.min(sections.length-1,index+(e.key==='j'?1:-1)))];
        if(next){e.preventDefault();location.hash=next.id;}
      }
      // Previous and next module follow the pager links the build drew in the header strip (2026-12-02).
      else if((e.key==='['||e.key===']')&&data.page==='module'){
        e.preventDefault();
        const link=$(`.module-pager a[data-pager="${e.key==='['?'prev':'next'}"]`);
        if(link)link.click();else status(e.key==='['?'This is the first module.':'This is the last module.');
      }
    });
  })();
  StudyCapabilityMap.install(document);
  updateProgress();
  const signatures=new Map();
  function changed(key,value){const signature=JSON.stringify(value);if(signatures.get(key)===signature)return false;signatures.set(key,signature);return true;}
  changed('inline',[store.get('comments'),store.get('answers'),store.get('commentLifecycle')]);
  store.subscribe((state,meta)=>{
    updateProgress();
    followTheme(state.prefs);
    const feedback=[state.comments,state.answers,state.commentLifecycle];
    if(changed('inline',feedback))inlineAnswers();
    if(data.page==='notebook'&&changed('notebook',[state.items,state.labs,feedback]))notebook();
    if(data.page==='requests'&&!$('#request-list textarea')&&changed('requests',feedback))requests();
    refreshReview();
    for(const [element,refresh] of practiceRefreshers){
      if(element.isConnected){
        // An exercise also refreshes when a feedback request for it arrives alone (another tab, the server): a queued
        // request is begun work (StudyPractice.exerciseStarted) but lives outside the item record (2026-12-04).
        const kind=element.dataset.kind,requested=kind==='exercise'||kind==='challenge'?Object.values(state.feedbackRequests||{}).some(r=>r?.itemId===element.id):false;
        const value=kind==='lab'?[state.labs?.[element.id],state.items?.[element.dataset.predictId]?.attempts]:requested?[state.items?.[element.id],true]:state.items?.[element.id];
        if(changed(element,value))refresh();
      }else{practiceRefreshers.delete(element);signatures.delete(element);}
    }
    for(const [el,refresh] of notesRefreshers){
      if(el.isConnected)refresh();else notesRefreshers.delete(el);
    }
    if(meta.persistenceError)status('Browser storage could not save this change: '+meta.persistenceError);
    if(meta.syncError)status('Saved locally; remote sync needs attention: '+meta.syncError);
  });
  // Clock-driven due counts and same-session relearning also update without a store write.
  setInterval(()=>{
    if(document.hidden)return;
    updateProgress();refreshReview();feedbackLabel();
  },30000);
})();
