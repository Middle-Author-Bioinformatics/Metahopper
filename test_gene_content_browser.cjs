/* Client filters, tooltips and exports preserve original sample/gene identity. */
const assert = require("assert"),
  fs = require("fs"),
  cp = require("child_process"),
  os = require("os"),
  path = require("path");
const api = require("./metahopper_gene_content.js");
const data = {
  genes: [
    { id: "hisG", category: "Biosynthesis", type: "CDS" },
    { id: "rplA", category: "Translation", type: "CDS" },
  ],
  genomes: [
    { id: "A/Sulcia", sample: "A", bin: "Sulcia", completeness_percent: 84.2 },
    { id: "B/Sulcia", sample: "B", bin: "Sulcia", completeness_percent: 10.1 },
    { id: "C/Sulcia", sample: "C", bin: "Sulcia" },
  ],
  matrix: [
    [
      {
        state: "Detected",
        copies: 1,
        evidence: "locusA",
        hits: [{ product: "Sample A product" }],
      },
      { state: "Pseudogene", copies: 1, evidence: "internal stop" },
    ],
    [
      { state: "Not detected", copies: null, evidence: "No exact match" },
      { state: "Putative", copies: 1, evidence: "truncated" },
    ],
    [
      { state: "Not assessed", copies: null, evidence: "stale annotation" },
      { state: "Not assessed", copies: null, evidence: "stale annotation" },
    ],
  ],
};
const original = JSON.stringify(data);
assert.deepEqual(api.filterView(data, { genes: "HIS", genomes: "B" }), {
  rows: [1],
  cols: [0],
});
assert.deepEqual(
  api.filterView(data, { genes: "his", category: "Translation" }).cols,
  [],
);
assert.deepEqual(api.filterView(data, { state: "Pseudogene" }).cols, [1]);
assert.deepEqual(api.filterView(data, { variable: true }).cols, [0, 1]);
assert.deepEqual(
  api.filterView(data, { genomes: "C", variable: true }).cols,
  [],
);
const info = api.cellInfo(data, 1, 0);
assert.equal(info.title, "hisG");
assert(info.rows.some((r) => r[0] === "Sample" && r[1] === "B"));
assert(info.rows.some((r) => r[0] === "Completeness" && r[1] === "10.1%"));
assert(
  info.rows.some(
    (r) => r[0] === "Meaning" && r[1].includes("does not establish"),
  ),
);
const filtered = api.filterView(data, { genomes: "B", genes: "rpl" }),
  svg = api.svgExport(data, filtered, "<Unsafe>");
assert(svg.includes("&lt;Unsafe&gt;"));
assert(svg.includes("rplA"));
assert(!svg.includes("hisG"));
assert(svg.includes("#9d83b4"));
const tsv = api.tsvExport(data, filtered);
assert(tsv.includes("B\tSulcia\trplA\tPutative"));
assert(!tsv.includes("locusA"));
assert.equal(JSON.stringify(data), original);
assert.equal(api.groups({ comparisons: [{ key: "Sulcia", data }] }).length, 1);
const root = fs.mkdtempSync(path.join(os.tmpdir(), "gene-content-"));
try {
  const source = path.join(root, "table.csv"),
    out = path.join(root, "out");
  fs.writeFileSync(
    source,
    "gene_name,gene_type,funct_category,GenomeA,GenomeB\nhisG,Protein,Biosynthesis,Functional,Absent\nrplA,Protein,Translation,Pseudogene,Putative\n",
  );
  cp.execFileSync(
    "python3",
    ["metahopper_gene_content.py", "--symcap-table", source, "-o", out],
    { cwd: __dirname },
  );
  const html = fs.readFileSync(path.join(out, "gene_content.html"), "utf8");
  assert(html.includes("matrix-tooltip"));
  assert(html.includes("pointermove"));
  assert(html.includes("Gene status"));
  assert(!html.includes("<script src="));
  assert(!html.includes(">?</text>"));
  assert(html.includes("canvas"));
} finally {
  fs.rmSync(root, { recursive: true, force: true });
}
console.log(
  "Gene-content dashboard: sample/gene/status/category filters, hover identity, filtered SVG/TSV exports and offline HTML passed",
);
