/* Local companion files are read only after explicit folder selection. No fetch/server. */
(function(){
 'use strict';
 var node=document.getElementById('metahopper-portable-assets');if(!node)return;
 var manifest=JSON.parse(node.textContent),files=new Map();
 var bar=document.createElement('div');bar.className='card row';bar.style.marginBottom='12px';
 var button=document.createElement('button');button.type='button';button.textContent='Open companion folder';
 var picker=document.createElement('input');picker.type='file';picker.multiple=true;picker.setAttribute('webkitdirectory','');picker.hidden=true;
 var status=document.createElement('span');status.className='note';status.setAttribute('role','status');status.textContent='Bin and file downloads work offline. Choose this extracted folder to enable automatic sequence exports.';
 bar.appendChild(button);bar.appendChild(picker);bar.appendChild(status);
 var wrap=document.querySelector('.wrap')||document.body;wrap.insertBefore(bar,wrap.firstChild);
 button.onclick=function(){picker.click();};
 picker.onchange=function(){
  var incoming=new Map(),ambiguous=new Set();
  Array.from(picker.files||[]).forEach(function(file){
   var path=file.webkitRelativePath||file.name,parts=path.split('/');
   // Match the declared path exactly after the one browser-supplied folder name.
   if(parts.length>1)path=parts.slice(1).join('/');
   if(!manifest.files[path])return;
   if(incoming.has(path))ambiguous.add(path);else incoming.set(path,file);
  });
  var mismatch=[];incoming.forEach(function(file,path){if(file.size!==manifest.files[path].size)mismatch.push(path);});
  if(ambiguous.size||mismatch.length){status.textContent='Companion files do not match this report. Choose the folder extracted from this ZIP.';return;}
  files=incoming;status.textContent=files.size+' companion files available for local export.';
  document.dispatchEvent(new CustomEvent('metahopper:portable-ready'));
 };
 window.metahopperPortableFile=function(path){return files.get(path)||null;};
 window.metahopperPortableLoadAsset=async function(path){
  var file=files.get(path),expected=manifest.files[path];
  if(!file||!expected)throw Error('Choose the extracted report folder using Open companion folder, or use the individual FASTA/GFA picker.');
  if(file.size>512*1024*1024)throw Error('Use the local FASTA/GFA picker to stream this large file.');
  var buffer=await file.arrayBuffer();
  if(crypto.subtle){var hash=await crypto.subtle.digest('SHA-256',buffer),hex=Array.from(new Uint8Array(hash),function(v){return v.toString(16).padStart(2,'0');}).join('');if(hex!==expected.sha256)throw Error('Companion file checksum mismatch: '+path);}
  return buffer;
 };
 // The report is initialized before this trailing script. Notify it of availability.
 document.dispatchEvent(new CustomEvent('metahopper:portable-ready'));
})();
