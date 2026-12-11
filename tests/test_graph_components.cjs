/* A 500-contig request can be explored without silently losing selected segments. */
const fs=require('fs'),vm=require('vm'),path=require('path'),os=require('os'),cp=require('child_process');
const directory=fs.mkdtempSync(path.join(os.tmpdir(),'mh-components-'));
try{
 cp.execFileSync('python3',[path.join(__dirname,'graph_browser_fixture.py'),directory],{cwd:require('node:path').resolve(__dirname,'..')});
 process.argv[2]=path.join(directory,'metahopper_report.html');
 const harness=fs.readFileSync(path.join(__dirname,'test_report_frontend.cjs'),'utf8');
 const setup=harness.slice(0,harness.indexOf('vm.runInNewContext(script,sandbox'));
 const body=String.raw`
const many=JSON.parse(JSON.stringify(initial));
many.scatter.ids=Array.from({length:500},(_,i)=>'contig_'+i);
Object.keys(many.scatter.numeric).forEach(field=>many.scatter.numeric[field]=many.scatter.ids.map((_,i)=>field==='length'?1000:i+1));
Object.values(many.scatter.categorical).forEach(field=>field.codes=many.scatter.ids.map(()=>0));
many.assemblyGraphs={schema:'metahopper-graphs-1',run_name:initial.runName,stage:'final',lengths:{},graphs:[{id:'assembly/test.gfa',nodes:[],links:[]}],contigs:{},unmapped:{},warnings:[]};
many.scatter.ids.forEach((cid,i)=>{many.assemblyGraphs.lengths[cid]=1000;many.assemblyGraphs.graphs[0].nodes.push({id:String(i),length:1000});many.assemblyGraphs.contigs[cid]=[{graph:'assembly/test.gfa',steps:[[String(i),'+']],method:'test'}];});
const largeScript=script.replace(/var DATA = .*?;\s*\/\*/s,'var DATA = '+JSON.stringify(many)+';\n /*');
vm.runInNewContext(largeScript,sandbox,{timeout:10000});
const el=id=>elements.get(id);window.MHBinarenaView.restore(many.scatter.ids);el('graph-limit').value='200';
(async()=>{
 await el('graph-open').click();assert.equal(el('graph-hops').value,'0');assert.equal(el('graph-labels').value,'no');
 assert(el('graph-status').textContent.includes('500 selected segments exceed the 200 node limit'));
 assert(el('graph-status').textContent.includes('No selected segments have been silently dropped'));
 assert.equal(el('graph-component').children.length,501);assert(el('graph-component-status').textContent.includes('500 connected component(s)'));
 el('graph-component').value='0';el('graph-component').onchange();assert(el('graph-status').textContent.includes('1 segments; 0 links'));
 el('graph-limit').value='500';el('graph-component').value='all';el('graph-component').onchange();assert(el('graph-status').textContent.includes('500 segments; 0 links'));
 el('scatter-zoom-in').click();el('scatter-zoom-out').click();el('scatter-fit').click();el('clr').click();assert.equal(window.MHBinarenaView.capture().length,0);
 console.log('500-contig graph request: component overview, explicit cap, component focus, zoom buttons and Clear selection passed');
})().catch(error=>{console.error(error);process.exitCode=1;}).finally(()=>fs.rmSync(directory,{recursive:true,force:true}));
`;
 vm.runInNewContext(setup+body,{require,process,console,Blob,File,directory,path},{timeout:20000,filename:__filename});
}catch(error){fs.rmSync(directory,{recursive:true,force:true});throw error;}
