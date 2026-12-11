/* No request is made until a user clicks BLAST. Opens NCBI's editable search form. */
(function(){
 'use strict';
 if(window.MHSequenceActions)return;
 function clean(sequence,program){
  var value=String(sequence||'').replace(/\s/g,'').toUpperCase();
  if(program==='blastp')value=value.replace(/\*+$/,'');
  if(!value||value.length>200000||!(program==='blastn'?/^[ACGTRYSWKMBDHVNU]+$/:/^[A-Z*]+$/).test(value))throw Error('Sequence is empty, invalid, or exceeds the 200,000 character BLAST transfer limit.');
  return value;
 }
 function openBlast(program,sequence){
  sequence=clean(sequence,program);
  if(typeof window.metahopperOpenBlast==='function')return window.metahopperOpenBlast(program,sequence);
  if(window.parent!==window)throw Error('Update the hosted viewer to enable BLAST transfer, or use the portable report.');
  var popup=window.open('about:blank','_blank');
  if(!popup)throw Error('Allow a new tab for NCBI BLAST, then click again.');
  popup.opener=null;
  var form=popup.document.createElement('form');form.method='POST';form.action='https://blast.ncbi.nlm.nih.gov/Blast.cgi';
  [['PAGE_TYPE','BlastSearch'],['PROGRAM',program],['QUERY',sequence]].forEach(function(pair){var input=popup.document.createElement('input');input.type='hidden';input.name=pair[0];input.value=pair[1];form.appendChild(input);});
  popup.document.body.appendChild(form);form.submit();
 }
 async function copy(sequence){
  if(navigator.clipboard&&window.isSecureContext){try{await navigator.clipboard.writeText(sequence);return;}catch(error){/* fall back for opaque report frames */}}
  var area=document.createElement('textarea');area.value=sequence;area.setAttribute('readonly','');area.style.position='fixed';area.style.opacity='0';
  var host=document.querySelector&&document.querySelector('dialog[open]')||document.body;host.appendChild(area);area.select();
  var copied=false;try{copied=document.execCommand('copy');}finally{area.remove();}
  if(!copied)throw Error('Copy unavailable in this browser; select the sequence text and copy it.');
 }
 function bind(prefix,aa,nt){
  [['aa',aa,'blastp'],['nt',nt,'blastn']].forEach(function(item){
   var field=item[0],sequence=String(item[1]||'').replace(/\s/g,''),program=item[2];
   var button=document.getElementById(prefix+'-'+field+'-copy'),blast=document.getElementById(prefix+'-'+field+'-blast'),status=document.getElementById(prefix+'-'+field+'-status');
   if(!button||!blast||!status)return;
   button.disabled=blast.disabled=!sequence;status.textContent='';
   button.onclick=async function(){try{await copy(sequence);status.textContent='Copied sequence.';}catch(error){status.textContent=error.message;}};
   blast.onclick=async function(){try{await openBlast(program,sequence);status.textContent='Opened NCBI '+program.toUpperCase()+'. Review the search settings there.';}catch(error){status.textContent=error.message;}};
  });
 }
 window.MHSequenceActions={bind:bind,clean:clean,openBlast:openBlast};
})();
