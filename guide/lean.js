'use strict';
for(const button of document.querySelectorAll('.copy')){
  button.addEventListener('click',async()=>{
    const source=button.closest('.code').querySelector('code').textContent;
    try{await navigator.clipboard.writeText(source);button.textContent='Copied';}
    catch{window.prompt('Copy the selected code',source);}
    setTimeout(()=>{button.textContent='Copy code';},1500);
  });
}
const filter=document.getElementById('filter');
filter.addEventListener('input',()=>{
  let found=0;
  const query=filter.value.trim().toLowerCase();
  for(const entry of document.querySelectorAll('#check-list li')){
    entry.hidden=!entry.textContent.toLowerCase().includes(query);
    if(!entry.hidden)found++;
  }
  document.getElementById('empty').hidden=found!==0;
});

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
