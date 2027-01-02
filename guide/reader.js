'use strict';
(() => {
  const $ = id => document.getElementById(id);
  const items = [...$('paper').querySelectorAll('[data-type]')];
  const headings = [...$('paper').querySelectorAll('#abstract, h2[data-type], h3[data-type]')];
  const toc = new Map([...$('outline').querySelectorAll('a')].map(a=>[a.hash.slice(1),a]));
  const topics = {
    'sec-setting':'inverse','sec-resonances':'inverse','act-section':'inverse',
    'st-inverse':'inverse','sec-probes':'fields','sec-thresholds':'map',
    'sec-geometry':'map','sec-metric':'map','fam-examples':'fields',
    'sec-quartic':'triple','sec-cubic':'cubic','sec-obstructions':'limits',
    'sec-discussion':'map','app-unmarked':'map','app-checks':'noise'
  };
  const proofs = {'q-spec':'twoOvertones','q-one-damping':'quarticProduct','cu-inverse':'cubicProduct'};
  const small=matchMedia('(max-width: 1150px)'), narrow=matchMedia('(max-width: 870px)');
  const storageKey='photon-spheres:article-notes';
  const pdf=$('target-page').getAttribute('href').split('#')[0];
  const finder=$('finder');
  let current=0, size=1, openNotes=!small.matches, openToc=!narrow.matches;
  let notes={}, permanent=true;
  try {
    const raw=JSON.parse(localStorage.getItem(storageKey)||'{}');
    if(raw && typeof raw==='object') notes=Object.fromEntries(Object.entries(raw).filter(
        ([id,value])=>$(id)?.dataset.type && typeof value==='string'));
  } catch {permanent=false;}
  function panels(){
    document.body.classList.toggle('show-notes',openNotes);
    document.body.classList.toggle('show-outline',openToc);
    $('info-toggle').setAttribute('aria-expanded',String(openNotes));
    $('contents').setAttribute('aria-expanded',String(openToc));
  }
  function toggleNotes(on) {
    openNotes=on;
    if(on&&narrow.matches)openToc=false;
    panels();
  }
  $('contents').onclick=()=>{
    openToc=!openToc;
    if(openToc&&narrow.matches)openNotes=false;
    panels();
  };
  for (const media of [small,narrow]) media.addEventListener('change',()=>{
    openNotes=!small.matches;openToc=!narrow.matches;panels();
  });
  $('info-toggle').onclick=()=>toggleNotes(!openNotes);
  $('close-info').onclick=()=>{toggleNotes(false);$('info-toggle').focus();};
  $('reader-size').onclick=()=>{
    size=(size+1)%3;
    $('paper').style.setProperty('--reading-size',['.87em','1em','1.13em'][size]);
    $('reader-size').textContent=['A−','Aa','A+'][size];
  };
  $('outline').addEventListener('click',e=>{
    if(e.target.closest('a') && narrow.matches){openToc=false;panels();}
  });
  function link(id,text,extra=''){
    const a=document.createElement('a');
    a.href='#'+id;a.textContent=text;
    if(extra){const span=document.createElement('span');span.textContent=extra;a.append(span);}
    return a;
  }
  function listNotes(){
    const saved=items.filter(el=>notes[el.id]?.trim());
    $('note-count').textContent=saved.length?'('+saved.length+')':'';
    $('export').disabled=!saved.length;
    $('note-list').replaceChildren(...saved.map(el=>link(el.id,el.dataset.title,notes[el.id].slice(0,100))));
    if(!saved.length)$('note-list').textContent='Select an equation or result and type a note above.';
  }
  function feedback(){
    $('note-status').textContent=permanent?'Saved only in this browser.':'Browser storage unavailable. Export before closing.';
  }
  $('comment').addEventListener('input',()=>{
    const k=items[current].id, value=$('comment').value;
    if(value.trim())notes[k]=value;
    else delete notes[k];
    try{localStorage.setItem(storageKey,JSON.stringify(notes));permanent=true;}
    catch{permanent=false;}
    listNotes();feedback();
  });
  $('export').onclick=()=>{
    const saved=items.filter(el=>notes[el.id]?.trim());
    const body=['# '+document.title,'Jan Vorel · Reading notes',
      ...saved.map(el=>'## '+el.dataset.title+'\n\n[Article](letter.html#'+el.id+') · PDF p. '+el.dataset.page+'\n\n'+notes[el.id].trim())].join('\n\n');
    const url=URL.createObjectURL(new Blob([body+'\n'],{type:'text/markdown;charset=utf-8'}));
    const a=document.createElement('a');a.href=url;a.download='photon-sphere-notes.md';a.click();
    setTimeout(()=>URL.revokeObjectURL(url),2000);
  };
  $('copy').onclick=async()=>{
    const address=location.href.split('#')[0]+'#'+items[current].id;
    try{await navigator.clipboard.writeText(address);$('copy').textContent='Copied';}
    catch{window.prompt('Copy this link',address);}
    setTimeout(()=>{$('copy').textContent='Copy link';},1500);
  };
  function select(index,explicit=false){
    if(index<0||index>=items.length)return;
    const target=items[index], data=target.dataset;
    items[current].classList.remove('inspected');
    current=index;
    if(explicit)target.classList.add('inspected');
    $('target-title').textContent=data.title;
    $('target-note').textContent=data.note || $(data.unit)?.dataset.note || 'Select the next equation or result to explore its role in the proof.';
    $('target-page').href=pdf+'#page='+data.page;
    $('target-page').textContent='PDF p. '+data.page+' ↗';
    const lab = ['app-mag-check','sec-nled','eq-nled','prop-nled'].includes(target.id)?'inverse':
      ['thm-finite-fit','cu-condition','cu-error','sec-conditioning','app-small'].includes(target.id)?'noise':
      topics[data.unit] || 'start';
    $('target-lab').href='index.html#'+lab;
    $('target-lean').hidden=!proofs[target.id];
    if(proofs[target.id])$('target-lean').href='lean.html#'+proofs[target.id];
    $('comment').value=notes[target.id]||'';
    $('prev').disabled=!index;$('next').disabled=index===items.length-1;
    $('inspector').scrollTop=0;feedback();
  }
  function fromHash(){
    const el=$(decodeURIComponent(location.hash.slice(1)));
    if(!el)return;
    const target=el.closest('[data-type]') || items.filter(item=>item.compareDocumentPosition(el)&Node.DOCUMENT_POSITION_FOLLOWING).at(-1);
    if(target)select(items.indexOf(target),true);
  }
  function jump(id){
    if(location.hash==='#'+id){fromHash();$(id).scrollIntoView();}
    else location.hash=id;
  }
  window.addEventListener('hashchange',fromHash);
  $('prev').onclick=()=>{if(current>0)jump(items[current-1].id);};
  $('next').onclick=()=>{if(current<items.length-1)jump(items[current+1].id);};
  $('paper').addEventListener('click',e=>{
    const a=e.target.closest('a');
    const el=e.target.closest('[data-type]');
    if(a?.classList.contains('marker')){
      if(el)select(items.indexOf(el),true);
      toggleNotes(true);return;
    }
    if(!a&&el&&getSelection().isCollapsed){
      select(items.indexOf(el),true);
      if(!small.matches)toggleNotes(true);
    }
    if(narrow.matches){openToc=false;openNotes=false;panels();}
    else if(small.matches&&openNotes)toggleNotes(false);
  });
  const clean=s=>s.toLowerCase().normalize('NFD').replace(/[\u0300-\u036f]/g,'').trim();
  const search=items.map(el=>({
    id:el.id,label:el.dataset.title,page:el.dataset.page,
    content:clean([el.id,el.dataset.title,el.dataset.note,el.querySelector('h4')?.textContent||''].join(' '))
  }));
  function match(){
    let q=clean($('query').value);
    q=q.replace(/^eq\.?(?=\s|\d|\()\s*/,'equation ');
    const num=q.match(/^(?:equation\s*)?\(?(\d+)\)?$/);
    const exact=q.match(/^(theorem|proposition|lemma|corollary)\s*(\d+)$/);
    const terms=q.split(/\s+/);
    const results=search.filter(entry=>{
      if(!q)return entry.label.startsWith('Theorem ');
      if(num)return entry.label.startsWith('Equation '+num[1]+' ·');
      if(exact)return clean(entry.label).startsWith(exact[1]+' '+exact[2]+' ·');
      return terms.every(t=>entry.content.includes(t));
    });
    $('matches').textContent=q?results.length+' result'+(results.length===1?'':'s'):'The ten theorems';
    $('hits').replaceChildren(...results.map(entry=>link(entry.id,entry.label,'p. '+entry.page)));
    if(!results.length)$('hits').textContent='No match. For full-text search, use your browser’s Find command.';
    $('hits').scrollTop=0;
  }
  $('query').oninput=match;
  function openSearch(){
    if(narrow.matches)openToc=false;
    if(small.matches)openNotes=false;
    panels();match();finder.showModal();$('query').select();
  }
  $('search-open').onclick=openSearch;
  $('search-close').onclick=()=>finder.close();
  $('hits').addEventListener('click',e=>{
    const a=e.target.closest('a');if(!a)return;
    e.preventDefault();finder.close();jump(a.hash.slice(1));
  });
  $('query').onkeydown=e=>{
    if(e.key==='Enter'||e.key==='ArrowDown'){
      const a=$('hits').querySelector('a');
      if(a){e.preventDefault();if(e.key==='Enter')a.click();else a.focus();}
    }
  };
  document.addEventListener('keydown',e=>{
    if(finder.open||e.metaKey||e.altKey||e.ctrlKey)return;
    if(e.key==='Escape'){
      if(narrow.matches)openToc=false;
      toggleNotes(false);return;
    }
    if(e.key==='/'&&!e.target.closest('input, textarea, [contenteditable]')){e.preventDefault();openSearch();}
  });
  let active='', ticking=false;
  function update(){
    ticking=false;
    $('progress').style.width=(100*window.scrollY/Math.max(1,document.documentElement.scrollHeight-window.innerHeight))+'%';
    let index=0;
    for(let i=1;i<headings.length;i++){
      if(headings[i].getBoundingClientRect().top>120)break;
      index=i;
    }
    const here=headings[index];
    if(here.id===active)return;
    if(active)toc.get(active)?.removeAttribute('aria-current');
    active=here.id;
    $('trail').textContent=here.dataset.title;
    const nav=toc.get(active);
    if(nav){
      nav.setAttribute('aria-current','location');
      const p=nav.getBoundingClientRect(),box=$('outline').getBoundingClientRect();
      if(p.top<box.top+25||p.bottom>box.bottom-25)
        $('outline').scrollTop+=p.top-box.top-70;
    }
    if(!items[current].classList.contains('inspected') && document.activeElement!==$('comment'))select(items.indexOf(here));
  }
  window.addEventListener('scroll',()=>{if(!ticking)requestAnimationFrame(update);ticking=true;},{passive:true});
  panels();listNotes();select(0);fromHash();update();
})();

for (const el of document.querySelectorAll('#paper .scroll-math')) el.classList.add('math-scroll')
for (const el of document.querySelectorAll('#paper .scroll-table')) el.classList.add('table-scroll')

/* Evolvion guide interface */
;(() => {
  if (typeof document === 'undefined' || !document.currentScript || document.getElementById('evg-assets')) return
  const css = document.createElement('link'), js = document.createElement('script')
  css.id = 'evg-assets'
  css.rel = 'stylesheet'
  css.href = 'guide/evolvion.css?v=9af025578d4a'
  js.src = 'guide/evolvion.js?v=9af025578d4a'
  document.head.append(css, js)
})()
/* End Evolvion guide interface */
