/* Filtering a generated comparison must preserve genome/gene identity. */
const fs=require('fs'),os=require('os'),path=require('path'),vm=require('vm'),assert=require('assert'),cp=require('child_process');
const root=fs.mkdtempSync(path.join(os.tmpdir(),'gene-content-'));
try {
 const source=path.join(root,'table.csv'),out=path.join(root,'output');
 fs.writeFileSync(source,'gene_name,gene_type,funct_category,GenomeA,GenomeB\nhisG,Protein,Biosynthesis,Functional,Absent\nrplA,Protein,Translation,Pseudogene,Putative\n');
 cp.execFileSync('python3',['metahopper_gene_content.py','--symcap-table',source,'-o',out],{cwd:__dirname});
 const html=fs.readFileSync(path.join(out,'gene_content.html'),'utf8');
 const payload=html.match(/id="data">([\s\S]*?)<\/script>/)[1];
 const code=html.match(/<script>([\s\S]*?)<\/script>/)[1];
 const elements=new Map();
 for(const id of ['data','genes','genomes','category','reset','count'])elements.set(id,{value:'',textContent:id==='data'?payload:'',listeners:{},addEventListener(type,fn){this.listeners[type]=fn;}});
 const geneNodes=[0,1,0,1,0,1].map(i=>({dataset:{gene:String(i)},hidden:false}));
 const genomeNodes=[0,1].map(i=>({dataset:{genome:String(i)},hidden:false}));
 const document={getElementById:id=>elements.get(id),querySelectorAll:s=>s==='[data-gene]'?geneNodes:genomeNodes};
 vm.runInNewContext(code,{document,Set,Number,JSON});
 assert(elements.get('count').textContent.includes('2 genomes/bins × 2 genes'));
 elements.get('genes').value='HIS';elements.get('genes').listeners.input();
 assert(geneNodes.every(n=>n.hidden===(n.dataset.gene==='1')));
 elements.get('genomes').value='genomeb';elements.get('genomes').listeners.input();
 assert(genomeNodes[0].hidden&&!genomeNodes[1].hidden);
 elements.get('category').value='Translation';elements.get('category').listeners.input();
 assert(geneNodes.every(n=>n.hidden),'gene and category filters should intersect');
 elements.get('reset').onclick();assert(geneNodes.every(n=>!n.hidden)&&genomeNodes.every(n=>!n.hidden));
 assert.equal(elements.get('data').textContent,payload,'filters modified source calls');
 console.log('Gene-content HTML: gene/genome/category intersection, reset and immutable source data passed');
}finally{fs.rmSync(root,{recursive:true,force:true});}
