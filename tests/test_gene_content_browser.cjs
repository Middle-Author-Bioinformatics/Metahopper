/* Client filters, tooltips and exports preserve original sample/gene identity. */
const assert = require("assert"),
  fs = require("fs"),
  cp = require("child_process"),
  os = require("os"),
  path = require("path");
const api = require("../helper_script/_internal/metahopper_gene_content.js");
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
    ["helper_script/metahopper_gene_content.py", "--symcap-table", source, "-o", out],
    { cwd:require('node:path').resolve(__dirname,'..') },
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
// Evidence-source switching must not manufacture HMM calls from annotation rows.
const hmm = {
  ...data,
  mode: "pathway-hmm",
  genes: [
    {
      id: "component_A",
      type: "HMM component",
      category: "Synthetic pathway",
      models: ["PROFILE_A"],
    },
  ],
  matrix: data.genomes.map((_, i) => [
    {
      state: i === 0 ? "Detected" : i === 1 ? "Not assayed" : "Not assessed",
      copies: i === 0 ? 1 : null,
      evidence: "Saved HMM call",
      assay_scope: i === 1 ? "not_assayed" : "targeted",
      hits:
        i === 0
          ? [
              {
                model_accession: "PROFILE_A",
                status: "accepted",
                target_call: "specific",
                sequence_evalue: "1e-30",
                sequence_bit_score: "101",
                hmm_coverage: 0.9,
              },
            ]
          : [],
    },
  ]),
};
assert.equal(api.getMatrix({ data, hmm }, "annotation").mode, data.mode);
assert.equal(api.getMatrix({ data, hmm }, "hmm").genes[0].id, "component_A");
assert.equal(api.getMatrix({ data }, "hmm").genes.length, 0);
assert(
  api
    .getMatrix({ data }, "hmm")
    .genomes.every((g) => g.status === "not assessed"),
);
const hmmInfo = api.cellInfo(hmm, 0, 0);
assert(hmmInfo.rows.some((r) => r[0] === "Models" && r[1] === "PROFILE_A"));
assert(hmmInfo.rows.some((r) => r[0] === "E-values" && r[1] === "1e-30"));
assert(hmmInfo.rows.some((r) => r[0] === "HMM coverage" && r[1] === "90.0%"));
assert.equal(api.labelFor(hmm, "Detected"), "Accepted HMM hit");
assert.equal(api.labelFor(hmm, "Not detected"), "No qualifying HMM hit");
assert.equal(api.labelFor(hmm, "Bin not recovered"), "Bin not recovered");
assert(api.helpFor(data, "Outside Bakta scope").includes("verified"));
const hmmSVG = api.svgExport(hmm, { rows: [0], cols: [0] }, "HMM source");
assert(hmmSVG.includes("Accepted HMM hit"));
assert(hmmSVG.includes("Synthetic pathway"));
assert(hmmSVG.includes("PathwayGenie HMM"));
assert(
  api.tsvExport(hmm, { rows: [0], cols: [0] }).includes("PathwayGenie HMMs"),
);
assert.equal(api.pngScale(1000, 500), 2);
assert(api.pngScale(100000, 20000) < 1);
assert(api.pngScale(100000, 20000) * 100000 <= 16384);
console.log(
  "Dual evidence sources: isolated data, unavailable HMM handling, model/score hover, full filtered SVG and PNG scaling passed",
);
