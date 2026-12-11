/* Real generated report, DOM/canvas harness; no browser package required. */
const fs=require('fs'),vm=require('vm'),path=require('path'),os=require('os'),cp=require('child_process');
const directory=fs.mkdtempSync(path.join(os.tmpdir(),'metahopper-graph-'));
try {
 const report=cp.execFileSync('python3',['tests/graph_browser_fixture.py',directory],{cwd:require('node:path').resolve(__dirname,'..'),encoding:'utf8'}).trim();
 const harness=fs.readFileSync(path.join(__dirname,'test_report_frontend.cjs'),'utf8');
 const setup=harness.slice(0,harness.indexOf('vm.runInNewContext(script,sandbox'));
 const body=String.raw`
context2d.rect=function(){};context2d.clip=function(){};
sandbox.TextDecoder=TextDecoder;sandbox.Uint8Array=Uint8Array;sandbox.File=File;sandbox.DecompressionStream=DecompressionStream;
const downloads=[];sandbox.URL.createObjectURL=blob=>{downloads.push(blob);return 'blob:test';};
const manifest=new Element('script');manifest.textContent=JSON.stringify({files:{'final/assembly/consolidated_contigs.fasta':{},'_compressed/another/graph.gfa.gz':{}}});elements.set('metahopper-assets',manifest);
sandbox.FileReader=class{readAsText(blob){blob.text().then(text=>{this.result=text;this.onload();}).catch(error=>this.onerror(error));}};
vm.runInNewContext(script,sandbox,{timeout:10000});
const el=id=>elements.get(id),cv=el('cv');
function wheel(delta){let prevented=false;cv.listeners.wheel({clientX:420,clientY:200,deltaY:delta,preventDefault(){prevented=true;}});return prevented;}
assert(!el('c').options.some(o=>['triage','retained','refinement_status'].includes(o.value)),'internal flags remain in colour choices');
for(const metric of ['length','GC','coverage','coding_density'])assert(el('size-by').options.some(o=>o.value===metric));
el('size-by').value='coverage';el('size-scale').value='lin';el('size-by').onchange();
const values=initial.scatter.numeric.coverage,zero=values.indexOf(0),maximum=values.indexOf(Math.max(...values)),middle=values.findIndex(v=>v>0&&v<Math.max(...values));
const linear=canvasFills.map(x=>x.point.r);assert.equal(linear[zero],2.2,'zero coverage should have a finite minimum radius');
el('size-scale').value='sq';el('size-scale').onchange();const squared=canvasFills.map(x=>x.point.r);
assert(squared[middle]<linear[middle]);assert.equal(squared[maximum],linear[maximum]);
el('size-scale').value='cube';el('size-scale').onchange();assert(canvasFills[middle].point.r<squared[middle]);
el('size-scale').value='sqrt';el('size-scale').onchange();assert(canvasFills[middle].point.r>linear[middle]);
el('size-scale').value='log';el('size-scale').onchange();assert(canvasFills.every(x=>Number.isFinite(x.point.r)));
el('size-by').value='uniform';el('size-by').onchange();assert(canvasFills.every(x=>x.point.r===4.5));
el('size-by').value='length';el('size-scale').value='sqrt';el('size-by').onchange();
const original=canvasFills.map(x=>({...x.point}));
assert(!wheel(-200),'normal scrolling was intercepted before enabling zoom');
el('scatter-zoom').click();assert.equal(el('scatter-zoom').attributes['aria-pressed'],'true');
assert(wheel(-200));assert(Math.abs(canvasFills[3].point.x-canvasFills[0].point.x)>Math.abs(original[3].x-original[0].x),'zoom did not enlarge plot coordinates');
const zoomed=canvasFills.map(x=>x.point.x);el('c').onchange();assert.deepEqual(canvasFills.map(x=>x.point.x),zoomed,'colour change discarded zoom');
cv.listeners.mousedown({clientX:420,clientY:200});cv.listeners.mousemove({clientX:460,clientY:210});events.mouseup({});
assert.equal(el('graph-open').disabled,true,'pan selected contigs');
el('scatter-fit').click();assert.deepEqual(canvasFills.map(x=>x.point.x),original.map(x=>x.x));
el('scatter-zoom').click();
el('xs').value='log';el('xs').onchange();assert.equal(canvasFills.length,3,'zero-valued coordinates must stay excluded on log axes');
el('scatter-zoom').click();assert(wheel(-100));assert(canvasFills.every(x=>Number.isFinite(x.point.x)&&Number.isFinite(x.point.y)));el('scatter-zoom').click();
el('xs').value='lin';el('xs').onchange();
cv.listeners.mousedown({clientX:0,clientY:0});for(const [x,y] of [[1000,0],[1000,520],[0,520],[0,0]])cv.listeners.mousemove({clientX:x,clientY:y});events.mouseup({shiftKey:false});
assert.equal(window.MHBinarenaView.capture().length,4);
el('size-by').value='GC';el('size-by').onchange();assert.equal(window.MHBinarenaView.capture().length,4,'sizing discarded selection');
function nodeGroups(){const svg=el('graph-stage').children[0];return svg.children.find(n=>n.tagName==='g').children.filter(n=>n.tagName==='g');}
(async()=>{
 await el('graph-open').click();
 assert.equal(nodeGroups().length,5);
 const nodes=nodeGroups(),first=nodes.find(n=>n.attributes['data-segment']==='seg_1'),second=nodes.find(n=>n.attributes['data-segment']==='seg_2');
 assert.equal(Number(second.children[0].attributes.width)/Number(first.children[0].attributes.width),2,'lengths are not proportional');
 assert(Number(second.children[0].attributes.height)>Number(first.children[0].attributes.height),'coverage did not affect thickness');
 second.onpointerenter({clientX:950,clientY:500});assert(el('graph-tooltip').textContent.includes('Coverage: 50.00× (GFA depth)'));
 nodes.find(n=>n.attributes['data-segment']==='context').onpointerenter({clientX:10,clientY:10});assert(el('graph-tooltip').textContent.includes('Coverage: not available'));
 assert.equal(elements.has('graph-detail'),false,'click-to-detail panel remains');
 first.click();assert.equal(first.attributes['aria-pressed'],'true');assert.equal(el('graph-selection-count').textContent,'1 nodes selected');
 const svg=el('graph-stage').children[0];
 first.onpointerdown({clientX:100,clientY:100,pointerId:1,stopPropagation(){}});
 svg.onpointermove({clientX:130,clientY:110});svg.onpointerup({});first.onclick({detail:1});
 assert.equal(el('graph-selection-count').textContent,'1 nodes selected','drag changed node selection');
 first.onpointerdown({clientX:100,clientY:100,pointerId:1,stopPropagation(){}});svg.onpointerup({});first.onclick({detail:1});
 assert.equal(el('graph-selection-count').textContent,'0 nodes selected','captured mouse click toggled twice');first.click();
 el('graph-export-tsv').click();let text=await downloads.pop().text();assert(text.includes('seg_1\t1000\t0\tmapped_contig'));
 // A local source graph supplies both report-mapped and neighbour-only nodes.
 el('graph-select-all').click();assert.equal(el('graph-selection-count').textContent,'5 nodes selected');
 el('graph-sequence-source').value='assembly/preliminary_graph.gfa';
 el('graph-sequence-file').files=[new File([fs.readFileSync(path.join(directory,'assembly/preliminary_graph.gfa'))],'source.gfa')];
 el('graph-sequence-file').onchange.call(el('graph-sequence-file'));
 await el('graph-export-fasta').click();text=await downloads.pop().text();
 assert.equal((text.match(/^>/gm)||[]).length,5);assert(text.includes('segment=context'));assert(text.includes('coverage=0'));
 assert(text.split('\n').filter(x=>!x.startsWith('>')).join('').includes('G'.repeat(500)));
 el('graph-select-none').click();assert(el('graph-export-fasta').disabled);
 first.click();assert.equal(el('graph-selection-count').textContent,'1 nodes selected');
 // Replacing with a sequence-free local GFA must not silently emit a partial FASTA.
 el('graph-sequence-file').files=[new File(['S\tseg_1\t*\tLN:i:1000\n'],'missing.gfa')];el('graph-sequence-file').onchange.call(el('graph-sequence-file'));
 await el('graph-export-fasta').click();assert.equal(downloads.length,0);assert(el('graph-export-status').textContent.includes('No partial FASTA'));
 // Gzip cloud GFA export retains neighbour-only source sequences and namespaces.
 const cloud=JSON.parse(JSON.stringify(initial.assemblyGraphs));
 cloud.graphs[0].id='another/graph.gfa';cloud.graphs[0].source='another/graph.gfa';
 Object.values(cloud.contigs).forEach(ms=>ms.forEach(m=>m.graph='another/graph.gfa'));
 el('graph-file').files=[{size:2000,text:async()=>JSON.stringify(cloud)}];await el('graph-file').onchange.call(el('graph-file'));
 const requests=[];
 window.metahopperLoadAsset=async logical=>{requests.push(logical);const bytes=require('zlib').gzipSync(fs.readFileSync(path.join(directory,'assembly/preliminary_graph.gfa')));return bytes.buffer.slice(bytes.byteOffset,bytes.byteOffset+bytes.byteLength);};
 el('graph-select-all').click();await el('graph-export-fasta').click();text=await downloads.pop().text();
 assert.equal((text.match(/^>/gm)||[]).length,5);assert(text.includes('source=another%2Fgraph.gfa'));assert.deepEqual(requests,['_compressed/another/graph.gfa.gz']);
 // Fallback to one reverse-oriented report contig reconstructs source orientation.
 const cid=initial.scatter.ids[0],mapped=cloud.contigs[cid][0];mapped.steps[0][1]='-';
 const sequence='A'.repeat(cloud.lengths[cid]);
 cloud.graphs[0].id='not-published.gfa';Object.values(cloud.contigs).forEach(ms=>ms.forEach(m=>m.graph='not-published.gfa'));
 await el('graph-file').onchange.call(el('graph-file'));
 window.metahopperLoadAsset=async logical=>new TextEncoder().encode('>'+cid+'\n'+sequence+'\n').buffer;
 const reverseNode=nodeGroups().find(n=>n.attributes['data-segment']===mapped.steps[0][0]);reverseNode.click();
 await el('graph-export-fasta').click();text=await downloads.pop().text();
 assert.equal(text.split('\n').filter(x=>!x.startsWith('>')).join(''),'T'.repeat(sequence.length));
 el('graph-close').click();assert.equal(el('graph-tooltip').style.display,'none');
 console.log('Graph scaling, coverage hover, node selection/exports, missing sequences, scatter zoom/pan/lasso passed');
})().catch(error=>{console.error(error);process.exitCode=1;}).finally(()=>fs.rmSync(directory,{recursive:true,force:true}));
`;
 process.argv[2]=report;
 vm.runInNewContext(setup+body,{require,process,console,Blob,File,TextDecoder,DecompressionStream,directory,TextEncoder,path},{timeout:20000,filename:__filename});
} catch(error) {fs.rmSync(directory,{recursive:true,force:true});throw error;}
