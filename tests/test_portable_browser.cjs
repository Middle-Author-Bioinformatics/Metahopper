/* Open the actual ZIP's HTML and local assets against the report DOM harness. */
const fs=require('fs'),vm=require('vm'),path=require('path'),os=require('os'),cp=require('child_process');
const directory=fs.mkdtempSync(path.join(os.tmpdir(),'mh-portable-'));
try{
 cp.execFileSync('python3',['-c',String.raw`
from pathlib import Path
import sys, zipfile
from tests.graph_browser_fixture import fixture
from helper_script.metahopper_package import create_package
root=Path(sys.argv[1]);fixture(root);create_package(root,log=lambda *_:None)
with zipfile.ZipFile(root/'metahopper_portable.zip') as archive: archive.extractall(root/'delivery')
`,directory],{cwd:require('node:path').resolve(__dirname,'..')});
 process.argv[2]=path.join(directory,'delivery/metahopper_report.html');
 const harness=fs.readFileSync(path.join(__dirname,'test_report_frontend.cjs'),'utf8');
 const setup=harness.slice(0,harness.indexOf('vm.runInNewContext(script,sandbox'));
 const body=String.raw`
const manifest=JSON.parse(html.match(/id="metahopper-portable-assets"[^>]*>([\s\S]*?)<\/script>/)[1]);
elements.get('metahopper-portable-assets').textContent=JSON.stringify(manifest);
const downloads=[],wrap=new Element('div');wrap.insertBefore=function(node){this.children.unshift(node);};
document.querySelector=selector=>selector==='.wrap'?wrap:null;
document.dispatchEvent=event=>events[event.type]?.(event);
sandbox.TextDecoder=TextDecoder;sandbox.File=File;sandbox.crypto=require('crypto').webcrypto;
sandbox.FileReader=class{readAsText(blob){blob.text().then(text=>{this.result=text;this.onload();}).catch(error=>this.onerror(error));}};
sandbox.URL.createObjectURL=blob=>{downloads.push(blob);return 'blob:test';};
vm.runInNewContext(script,sandbox,{timeout:10000});
const portable=Array.from(html.matchAll(/<script>([\s\S]*?)<\/script>/g),m=>m[1]).find(code=>code.includes('window.metahopperPortableFile=function'));
vm.runInNewContext(portable,sandbox,{timeout:10000});
const bar=wrap.children[0],picker=bar.children[1],status=bar.children[2];
function local(logical,content){const file=new File([content],logical.split('/').pop());Object.defineProperty(file,'webkitRelativePath',{value:'delivery/'+logical});return file;}
picker.files=Object.keys(manifest.files).map(logical=>local(logical,fs.readFileSync(path.join(directory,'delivery',logical))));picker.onchange();
assert(status.textContent.includes('companion files available'));
const el=id=>elements.get(id),cid=initial.scatter.ids[0];
(async()=>{
 const text=new TextDecoder().decode(await window.metahopperPortableLoadAsset('assembly_graphs.final.json'));assert.equal(JSON.parse(text).run_name,initial.runName);
 window.MHBinarenaView.restore([cid]);await el('graph-open').click();el('graph-select-all').click();await el('graph-export-fasta').click();
 assert.equal((await downloads.pop().text()).match(/^>/gm).length,3,'one-link selected source must include mapped and context segments');
 el('graph-close').click();el('lbl').value='Portable';el('assign').click();await el('expfa').click();
 for(let n=0;n<100&&!downloads.length;n++)await new Promise(resolve=>setImmediate(resolve));
 assert((await downloads.pop().text()).startsWith('>'+cid+'\n'));
 const before=window.metahopperPortableFile(manifest.fasta);picker.files=[local(manifest.fasta,'short')];picker.onchange();assert(status.textContent.includes('do not match'));assert.equal(window.metahopperPortableFile(manifest.fasta),before);
 console.log('Portable ZIP: folder selection, manifest, no-server graph/source loading and streamed manual-bin FASTA passed');
})().catch(error=>{console.error(error);process.exitCode=1;}).finally(()=>fs.rmSync(directory,{recursive:true,force:true}));
`;
 vm.runInNewContext(setup+body,{require,process,console,Blob,File,TextEncoder,TextDecoder,DecompressionStream,setImmediate,directory,path},{timeout:20000,filename:__filename});
}catch(error){fs.rmSync(directory,{recursive:true,force:true});throw error;}
