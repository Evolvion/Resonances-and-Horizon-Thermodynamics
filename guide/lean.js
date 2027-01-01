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
