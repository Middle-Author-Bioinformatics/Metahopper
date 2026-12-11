/* Local-only gene-content viewer. Canvas draws only the visible matrix viewport. */
(function () {
  "use strict";
  const LABELS = {
    Functional: "Source functional",
    Detected: "Detected",
    Pseudogene: "Flagged pseudogene",
    Putative: "Uncertain / partial",
    "Not detected": "Not detected",
    "Not assessed": "Analysis unavailable",
    "Bin not recovered": "Bin not recovered",
    "Outside Bakta scope": "Outside Bakta scope",
    Absent: "Source absent",
    "Not assayed": "Outside assay scope",
    "Candidate hit": "Candidate / review hit",
  };
  const COLORS = {
    Functional: "#205f5a",
    Detected: "#287f79",
    Pseudogene: "#c99a35",
    Putative: "#9d83b4",
    "Not detected": "#e5eaee",
    "Not assessed": "#b7c4ce",
    Absent: "#ffffff",
    "Not assayed": "#e5d9c5",
    "Bin not recovered": "#f2f4f5",
    "Outside Bakta scope": "#e5d9c5",
    "Candidate hit": "#7a9cbd",
  };
  const HELP = {
    Functional: "Classified as functional by the imported source.",
    Detected:
      "Matching named annotation; function is not experimentally established.",
    Pseudogene: "Flagged as pseudogenized in the saved annotation.",
    Putative: "Only partial, truncated or pseudogene annotations were found.",
    "Not detected":
      "No exact gene-name match in a current annotation. This does not establish biological absence.",
    "Not assessed":
      "Required annotation results are missing, failed or stale. See the analysis audit.",
    "Bin not recovered":
      "No bin for this genus was recovered in this sample; this is not a missing analysis or a gene-absence call.",
    Absent:
      "Classified as absent by the imported source; not inferred by this exporter.",
  };
  HELP["Outside Bakta scope"] =
    "Bakta supports bacterial bins. A saved scope skip was verified against the current FASTA; this is not a missing analysis.";
  HELP["Not assayed"] =
    "This component was outside the configured assay, or only fusion evidence was searched.";
  HELP["Candidate hit"] =
    "A review/candidate hit was recorded, without accepted component evidence.";
  const isHMM = (data) => data.mode === "pathway-hmm";
  const labelFor = (data, state) =>
    isHMM(data)
      ? {
          Detected: "Accepted HMM hit",
          "Not detected": "No qualifying HMM hit",
        }[state] || LABELS[state]
      : LABELS[state];
  const helpFor = (data, state) =>
    isHMM(data)
      ? {
          Detected:
            "Accepted HMM component evidence. Model specificity and activity require separate interpretation.",
          "Not detected":
            "The component was assayed, with no accepted HMM hit. This does not establish biological absence.",
          "Not assessed":
            "Current input-verified HMM results are unavailable for this bin.",
        }[state] || HELP[state]
      : HELP[state];
  function getMatrix(item, basis = "annotation", categoryColors = {}) {
    const available =
      basis === "hmm"
        ? item.hmm || (isHMM(item.data) ? item.data : null)
        : !isHMM(item.data)
          ? item.data
          : null;
    if (available) return { ...available, category_colors: categoryColors };
    const message =
      basis === "hmm"
        ? "No saved PathwayGenie results are included in this comparison. Run PathwayGenie and regenerate from the saved sample directories."
        : "Bakta annotation evidence is not included in this standalone HMM export.";
    return {
      schema: "metahopper-gene-content-1",
      mode: basis === "hmm" ? "pathway-hmm" : "annotation-symbols",
      genes: [],
      genomes: item.data.genomes.map((g) => ({
        ...g,
        status: "not assessed",
        annotation_note: message,
      })),
      matrix: item.data.genomes.map(() => []),
      note: message,
      unavailable_reason: message,
      category_colors: categoryColors,
    };
  }
  function pngScale(width, height) {
    return Math.min(
      2,
      16384 / width,
      16384 / height,
      Math.sqrt(16000000 / (width * height)),
    );
  }
  const escape = (value) =>
    String(value ?? "").replace(
      /[&<>"']/g,
      (c) =>
        ({
          "&": "&amp;",
          "<": "&lt;",
          ">": "&gt;",
          '"': "&quot;",
          "'": "&#39;",
        })[c],
    );
  const percent = (v) =>
    v === null || v === undefined ? "Unavailable" : Number(v).toFixed(1) + "%";
  function groups(data) {
    return (
      data.comparisons || [
        {
          key: "comparison",
          label:
            data.genomes[0]?.bin?.replace(/_/g, " ") ||
            "Gene-content comparison",
          data,
        },
      ]
    );
  }
  function filterView(data, options = {}) {
    const genomeQuery = (options.genomes || "").toLowerCase(),
      geneQuery = (options.genes || "").toLowerCase();
    const rows = data.genomes
      .map((_, i) => i)
      .filter((i) =>
        (data.genomes[i].sample || data.genomes[i].id)
          .toLowerCase()
          .includes(genomeQuery),
      );
    const cols = data.genes
      .map((_, j) => j)
      .filter((j) => {
        const gene = data.genes[j];
        if (
          !(gene.id + (isHMM(data) ? " " + (gene.product || "") : ""))
            .toLowerCase()
            .includes(geneQuery) ||
          (options.category && gene.category !== options.category)
        )
          return false;
        const states = rows.map((i) => data.matrix[i][j].state);
        if (options.state && !states.includes(options.state)) return false;
        return (
          !options.variable ||
          new Set(
            states.filter(
              (s) =>
                ![
                  "Not assessed",
                  "Not assayed",
                  "Bin not recovered",
                  "Outside Bakta scope",
                ].includes(s),
            ),
          ).size > 1
        );
      });
    return { rows, cols };
  }
  function cellInfo(data, i, j) {
    const genome = data.genomes[i],
      gene = data.genes[j],
      cell = data.matrix[i][j];
    return {
      title: gene.id,
      rows: [
        ["Sample", genome.sample || genome.id],
        ["Genus / bin", genome.bin?.replace(/_/g, " ") || genome.id],
        [
          "Evidence source",
          isHMM(data) ? "PathwayGenie HMMs" : "Bakta / source annotations",
        ],
        ["Status", labelFor(data, cell.state)],
        ["Meaning", helpFor(data, cell.state)],
        [
          "Product",
          cell.hits?.[0]?.product ||
            cell.hits?.[0]?.source_product ||
            gene.product ||
            "Not supplied",
        ],
        ["Completeness", percent(genome.completeness_percent)],
        ["Contamination", percent(genome.contamination_percent)],
        [
          "Category",
          gene.category === "Unassigned" ? "Not supplied" : gene.category,
        ],
        [
          isHMM(data) ? "Accepted ORFs" : "Copies",
          cell.copies === null || cell.copies === undefined
            ? "No recorded count"
            : String(cell.copies),
        ],
        ...(isHMM(data)
          ? [
              [
                "Models",
                [
                  ...new Set(
                    (cell.hits || [])
                      .map((h) => h.model_accession)
                      .filter(Boolean),
                  ),
                ].join("; ") ||
                  (gene.models || []).join("; ") ||
                  "No model assigned",
              ],
              [
                "Hit calls",
                [
                  ...new Set(
                    (cell.hits || []).map(
                      (h) => h.status + " / " + h.target_call,
                    ),
                  ),
                ].join("; ") || "No recorded hits",
              ],
              [
                "Bit scores",
                (cell.hits || [])
                  .map((h) => h.sequence_bit_score)
                  .filter((v) => v !== undefined)
                  .join("; ") || "—",
              ],
              [
                "E-values",
                (cell.hits || [])
                  .map((h) => h.sequence_evalue)
                  .filter((v) => v !== undefined)
                  .join("; ") || "—",
              ],
              [
                "HMM coverage",
                (cell.hits || [])
                  .map((h) =>
                    h.hmm_coverage === undefined
                      ? ""
                      : percent(100 * Number(h.hmm_coverage)),
                  )
                  .filter(Boolean)
                  .join("; ") || "—",
              ],
              ["Assay scope", cell.assay_scope || "Unavailable"],
            ]
          : []),
        ["Evidence", cell.evidence || "No additional evidence"],
      ],
    };
  }
  function subset(data, view) {
    return {
      ...data,
      genomes: view.rows.map((i) => data.genomes[i]),
      genes: view.cols.map((j) => data.genes[j]),
      matrix: view.rows.map((i) => view.cols.map((j) => data.matrix[i][j])),
    };
  }
  function tsvExport(data, view) {
    const rows = [
      [
        "sample",
        "bin",
        "gene_name",
        "status",
        "copies",
        "evidence_source",
        "gene_type",
        "category",
        "completeness_percent",
        "contamination_percent",
        "evidence",
      ],
    ];
    view.rows.forEach((i) =>
      view.cols.forEach((j) => {
        const g = data.genomes[i],
          c = data.matrix[i][j];
        rows.push([
          g.sample || g.id,
          g.bin,
          data.genes[j].id,
          c.state,
          c.copies,
          isHMM(data) ? "PathwayGenie HMMs" : "Bakta / source annotations",
          data.genes[j].type,
          data.genes[j].category,
          g.completeness_percent,
          g.contamination_percent,
          c.evidence,
        ]);
      }),
    );
    return (
      rows
        .map((row) =>
          row
            .map((x) =>
              String(x ?? "")
                .replace(/\t/g, " ")
                .replace(/[\r\n]+/g, " "),
            )
            .join("\t"),
        )
        .join("\n") + "\n"
    );
  }
  function svgExport(data, view, title = "Gene-content comparison") {
    const d = subset(data, view),
      cw = 16,
      rh = 28,
      left = Math.min(
        650,
        Math.max(
          220,
          ...d.genomes.map((g) => (g.sample || g.id).length * 7 + 25),
        ),
      ),
      top = Math.max(180, ...d.genes.map((g) => g.id.length * 6 + 64));
    const width = Math.max(1100, left + d.genes.length * cw + 25),
      states = [...new Set(d.matrix.flatMap((r) => r.map((c) => c.state)))],
      cats = [...new Set(d.genes.map((g) => g.category))].filter(
        (c) => c !== "Unassigned",
      );
    const legends = states
      .map((state) => ({ label: labelFor(data, state), color: COLORS[state] }))
      .concat(
        cats.map((c) => ({
          label: c,
          color: d.category_colors?.[c] || "#75968f",
        })),
      );
    let x = 16,
      y = top + rh * d.genomes.length + 28;
    const positioned = [];
    legends.forEach((item) => {
      if (x + item.label.length * 6 + 35 > width - 15) {
        x = 16;
        y += 23;
      }
      positioned.push({ ...item, x, y });
      x += item.label.length * 6 + 40;
    });
    const height = y + 60;
    const out = [
      `<svg xmlns="http://www.w3.org/2000/svg" width="${width}" height="${height}" viewBox="0 0 ${width} ${height}" role="img" aria-label="${escape(title)}"><rect width="100%" height="100%" fill="white"/><g font-family="sans-serif"><text x="16" y="28" font-size="18">${escape(title)}</text>`,
    ];
    d.genes.forEach((g, j) => {
      const x = left + j * cw;
      out.push(
        `<text transform="translate(${x + 12},${top - 14}) rotate(-90)" font-size="10">${escape(g.id)}</text>`,
      );
      if (g.category !== "Unassigned")
        out.push(
          `<rect x="${x + 1}" y="${top - 8}" width="${cw - 2}" height="5" fill="${d.category_colors?.[g.category] || "#75968f"}"/>`,
        );
    });
    d.genomes.forEach((g, i) => {
      const y = top + i * rh;
      out.push(
        `<text x="${left - 10}" y="${y + 18}" text-anchor="end" font-size="11">${escape(g.sample || g.id)}</text>`,
      );
      d.genes.forEach((gene, j) => {
        const c = d.matrix[i][j],
          x = left + j * cw;
        out.push(
          `<g><title>${escape((g.sample || g.id) + " | " + gene.id + " | " + labelFor(data, c.state) + " | " + c.evidence)}</title><rect x="${x + 1}" y="${y + 1}" width="${cw - 2}" height="${rh - 4}" fill="${COLORS[c.state]}" stroke="#cbd5e1" stroke-width=".5"/>`,
        );
        if (c.state === "Not assessed" || c.state === "Putative")
          out.push(
            `<path d="M${x + 2},${y + rh - 5} L${x + cw - 2},${y + 2}" stroke="#617785"/>`,
          );
        if (c.copies > 1)
          out.push(
            `<text x="${x + cw / 2}" y="${y + 17}" text-anchor="middle" font-size="9" fill="white">${Number(c.copies)}</text>`,
          );
        out.push("</g>");
      });
    });
    positioned.forEach((item) =>
      out.push(
        `<rect x="${item.x}" y="${item.y}" width="12" height="16" fill="${item.color}" stroke="#b7c4ce"/><text x="${item.x + 18}" y="${item.y + 12}" font-size="10">${escape(item.label)}</text>`,
      ),
    );
    out.push(
      `<text x="16" y="${height - 16}" font-size="11">${isHMM(data) ? "PathwayGenie HMM component evidence" : "Bakta / source annotations"}. Not detected is not confirmed biological absence.</text></g></svg>`,
    );
    return out.join("");
  }
  async function pngBlob(svg) {
    const url = URL.createObjectURL(
      new Blob([svg], { type: "image/svg+xml;charset=utf-8" }),
    );
    try {
      const image = new Image();
      image.src = url;
      await image.decode();
      const scale = pngScale(image.naturalWidth, image.naturalHeight),
        canvas = document.createElement("canvas");
      canvas.width = Math.max(1, Math.round(image.naturalWidth * scale));
      canvas.height = Math.max(1, Math.round(image.naturalHeight * scale));
      const ctx = canvas.getContext("2d");
      if (!ctx)
        throw Error("PNG rendering is unavailable in this browser; use SVG.");
      ctx.fillStyle = "#fff";
      ctx.fillRect(0, 0, canvas.width, canvas.height);
      ctx.drawImage(image, 0, 0, canvas.width, canvas.height);
      return await new Promise((resolve, reject) =>
        canvas.toBlob(
          (blob) =>
            blob
              ? resolve(blob)
              : reject(
                  Error(
                    "PNG rendering failed. Try filtering the matrix or use SVG.",
                  ),
                ),
          "image/png",
        ),
      );
    } finally {
      URL.revokeObjectURL(url);
    }
  }
  const API = {
    getMatrix,
    pngScale,
    labelFor,
    helpFor,
    filterView,
    cellInfo,
    subset,
    tsvExport,
    svgExport,
    groups,
    LABELS,
    COLORS,
  };
  if (typeof module === "object" && module.exports) module.exports = API;
  if (typeof document === "undefined") return;
  const source = document.getElementById("data");
  if (!source) return;
  const D = JSON.parse(source.textContent),
    G = groups(D);
  let active = 0,
    basis = isHMM(D) ? "hmm" : "annotation",
    colWidth = 16,
    view = { rows: [], cols: [] },
    cellCursor = null;
  const E = (id) => document.getElementById(id),
    fmt = (n) => Number(n).toLocaleString(),
    current = () => getMatrix(G[active], basis, D.category_colors || {});
  const sampleNames = D.samples || [
    ...new Set(G.flatMap((g) => g.data.genomes.map((x) => x.sample || x.id))),
  ];
  const selectionText =
    D.selection_mode === "best-sample-completeness"
      ? `At least one sample has saved CheckM completeness above ${D.minimum_completeness}%. All samples are then retained for comparison.`
      : "Explicitly selected comparison. Completeness was not used to filter these uploaded or selected rows.";
  E("gene-content-app").innerHTML =
    `<div class="shell"><section class="stats" aria-label="Comparison summary"><div class="stat"><strong>${G.length}</strong><span>${D.comparisons ? "Included genera" : "Selected lineage"}</span></div><div class="stat"><strong>${sampleNames.length}</strong><span>Samples in this comparison</span></div><div class="stat"><strong id="stat-genes"></strong><span id="unit-label">Genes in selected genus</span></div><div class="stat"><strong id="stat-assessed"></strong><span>Assessed sample rows</span></div></section><div class="workspace"><aside class="sidebar"><span class="eyebrow">COMPARE WITHIN A LINEAGE</span><h2>Symbiont genera</h2><input id="taxon-search" aria-label="Find a genus" placeholder="Find a genus…" type="search"><nav id="taxa" class="taxa" aria-label="Symbiont genera"></nav><p class="sidebar-note">${escape(selectionText)}</p></aside><section class="panel"><div class="panel-heading"><div><span class="eyebrow">GENE-CONTENT MATRIX</span><h2 id="active-name"></h2><p id="active-note"></p></div><div class="export-buttons"><button class="button" id="export-tsv">Evidence TSV</button><button class="button primary" id="export-svg">Export SVG</button><button class="button primary" id="export-png">Export PNG</button></div></div><div class="evidence-switch" role="tablist" aria-label="Evidence source"><button id="basis-annotation" role="tab">Bakta annotations</button><button id="basis-hmm" role="tab">PathwayGenie HMMs</button></div><p id="export-status" class="export-status" role="status" hidden></p><div class="controls"><label><span id="query-label">Find a gene</span><input id="genes" type="search" placeholder="e.g. hisG or rpl"></label><label>Find a sample<input id="genomes" type="search" placeholder="Sample name…"></label><label><span id="state-filter-label">Genes with a call</span><select id="state"><option value="">All statuses</option></select></label><label id="category-control" hidden><span id="category-label">Functional category</span><select id="category"><option value="">All categories</option></select></label></div><div class="control-bottom"><label><input id="variable" type="checkbox">Show varying calls only</label><div class="zoom"><span>Column width</span><button class="button" id="zoom-out" aria-label="Narrower columns">−</button><button class="button" id="zoom-in" aria-label="Wider columns">+</button><button class="button" id="fit">Fit</button><button class="button" id="reset">Reset filters</button></div></div><div class="legend" id="state-legend" aria-label="Gene status legend"></div><div class="legend" id="category-legend" aria-label="Functional category legend" hidden></div><div class="category-note" id="category-note"></div><details class="assay-limitations" id="assay-limitations" hidden><summary id="assay-summary"></summary><p>These components are excluded from this comparison because the saved panels do not fully assay them across recovered, assessed bins. These are library limitations, not missing result files. Repeating the same search will not fix a missing or insufficiently specific model.</p><div class="audit-scroll" id="assay-list"></div></details><div class="matrix-summary"><span id="count" role="status"></span><span>Hover for details · click or Enter to pin evidence</span></div><div id="empty" class="empty" hidden></div><div class="matrix-scroll" id="matrix-scroll"><div class="matrix-space" id="matrix-space"><canvas id="matrix" class="matrix-canvas" tabindex="0" aria-label="Interactive gene-content matrix"></canvas></div></div><section class="evidence" id="evidence" aria-label="Pinned gene evidence" hidden></section><div class="footnote" id="view-note">Matching gene names are compared within each genus. Not detected is an annotation result, not confirmed gene loss. Pseudogene flags and partial calls preserve the saved annotation; they do not establish experimental function. Genus bins may include more than one genome or strain.</div></section></div><details class="selection-audit" id="selection-audit" hidden><summary>Genus selection and completeness evidence</summary><div class="audit-scroll" id="audit"></div></details><footer class="footer">Self-contained report · No installation or network connection required · Exports use the currently visible samples and genes.</footer></div>`;
  const canvas = E("matrix"),
    ctx = canvas.getContext("2d"),
    scroller = E("matrix-scroll"),
    space = E("matrix-space"),
    tip = E("matrix-tooltip");
  const geom = { left: 250, top: 160, rh: 42, width: 0, height: 0 };
  function listTaxa() {
    const q = E("taxon-search").value.toLowerCase();
    E("taxa").innerHTML =
      G.map((item, i) => {
        if (!item.label.toLowerCase().includes(q)) return "";
        const best = item.best_completeness;
        return `<button class="taxon" data-genus="${i}" aria-current="${i === active}"><strong>${escape(item.label)}</strong><span>${best === null || best === undefined ? "Completeness not supplied" : "Best completeness " + percent(best)} · ${fmt(getMatrix(item, basis).genes.length)} ${basis === "hmm" ? "components" : "genes"}</span></button>`;
      }).join("") || '<span class="sidebar-note">No matching genera</span>';
  }
  function infoNode(info, full = false) {
    const frag = document.createDocumentFragment(),
      h = document.createElement("h3");
    h.textContent = info.title;
    frag.appendChild(h);
    const dl = document.createElement("dl");
    info.rows
      .filter(
        ([label]) =>
          full ||
          ![
            "Evidence source",
            "Genus / bin",
            "Contamination",
            "Category",
            "Copies",
            "Accepted ORFs",
            "Hit calls",
            "Bit scores",
            "Assay scope",
          ].includes(label),
      )
      .forEach(([label, value]) => {
        if (!full && label === "Evidence" && String(value).length > 500)
          value =
            String(value).slice(0, 500) + "… Click to pin the full evidence.";
        const dt = document.createElement("dt"),
          dd = document.createElement("dd");
        dt.textContent = label;
        dd.textContent = value;
        dl.append(dt, dd);
      });
    frag.appendChild(dl);
    return frag;
  }
  function tooltip(info, event) {
    tip.replaceChildren(infoNode(info));
    tip.hidden = false;
    const w = tip.offsetWidth,
      h = tip.offsetHeight;
    tip.style.left =
      Math.max(8, Math.min(event.clientX + 16, window.innerWidth - w - 10)) +
      "px";
    tip.style.top =
      Math.max(8, Math.min(event.clientY + 15, window.innerHeight - h - 10)) +
      "px";
  }
  function hideTip() {
    tip.hidden = true;
  }
  function pin(i, j) {
    const panel = E("evidence");
    panel.replaceChildren(infoNode(cellInfo(current(), i, j), true));
    const close = document.createElement("button");
    close.className = "button close";
    close.textContent = "Close";
    close.onclick = () => {
      panel.hidden = true;
    };
    panel.prepend(close);
    panel.hidden = false;
  }
  function options() {
    return {
      genes: E("genes").value,
      genomes: E("genomes").value,
      state: E("state").value,
      category: E("category").value,
      variable: E("variable").checked,
    };
  }
  function resize() {
    const d = current(),
      width = scroller.clientWidth;
    geom.left = width < 650 ? 190 : 250;
    geom.width = width;
    geom.height = Math.min(
      geom.top + view.rows.length * geom.rh + 12,
      Math.max(320, Math.min(620, window.innerHeight * 0.63)),
    );
    scroller.style.height = geom.height + "px";
    space.style.width =
      Math.max(width, geom.left + view.cols.length * colWidth + 20) + "px";
    space.style.height =
      Math.max(geom.height, geom.top + view.rows.length * geom.rh + 12) + "px";
    const scale = window.devicePixelRatio || 1;
    canvas.style.width = width + "px";
    canvas.style.height = geom.height + "px";
    canvas.width = Math.round(width * scale);
    canvas.height = Math.round(geom.height * scale);
    ctx.setTransform(scale, 0, 0, scale, 0, 0);
    draw();
  }
  function draw() {
    const d = current(),
      { left, top, rh, width, height } = geom,
      sx = scroller.scrollLeft,
      sy = scroller.scrollTop;
    ctx.clearRect(0, 0, width, height);
    ctx.fillStyle = "#fff";
    ctx.fillRect(0, 0, width, height);
    const firstCol = Math.max(0, Math.floor(sx / colWidth)),
      lastCol = Math.min(
        view.cols.length,
        Math.ceil((sx + width - left) / colWidth) + 1,
      ),
      firstRow = Math.max(0, Math.floor(sy / rh)),
      lastRow = Math.min(
        view.rows.length,
        Math.ceil((sy + height - top) / rh) + 1,
      );
    ctx.save();
    ctx.beginPath();
    ctx.rect(left, top, width - left, height - top);
    ctx.clip();
    for (let a = firstRow; a < lastRow; a++) {
      const i = view.rows[a],
        y = top + a * rh - sy;
      ctx.fillStyle = a % 2 ? "#f7faf9" : "#fff";
      ctx.fillRect(left, y, width - left, rh);
      for (let b = firstCol; b < lastCol; b++) {
        const j = view.cols[b],
          c = d.matrix[i][j],
          x = left + b * colWidth - sx;
        ctx.fillStyle = COLORS[c.state];
        ctx.fillRect(x + 1, y + 8, Math.max(1, colWidth - 2), rh - 16);
        if (c.state === "Absent") {
          ctx.strokeStyle = "#bac9cf";
          ctx.strokeRect(x + 1, y + 8, Math.max(1, colWidth - 2), rh - 16);
        }
        if (c.state === "Not assessed" || c.state === "Putative") {
          ctx.strokeStyle = "#6e8390";
          ctx.lineWidth = 0.8;
          ctx.beginPath();
          ctx.moveTo(x + 2, y + rh - 9);
          ctx.lineTo(x + colWidth - 2, y + 9);
          ctx.stroke();
        }
        if (c.copies > 1 && colWidth >= 12) {
          ctx.fillStyle = "#fff";
          ctx.font = "9px system-ui";
          ctx.textAlign = "center";
          ctx.fillText(String(c.copies), x + colWidth / 2, y + rh / 2 + 3);
        }
      }
    }
    ctx.restore();
    ctx.fillStyle = "#f8faf9";
    ctx.fillRect(0, 0, width, top);
    ctx.fillRect(0, top, left, height - top);
    ctx.save();
    ctx.beginPath();
    ctx.rect(left, 0, width - left, top);
    ctx.clip();
    for (let b = firstCol; b < lastCol; b++) {
      const j = view.cols[b],
        x = left + b * colWidth - sx;
      ctx.save();
      ctx.translate(x + colWidth * 0.73, top - 18);
      ctx.rotate(-Math.PI / 2);
      ctx.fillStyle = "#405e68";
      ctx.textAlign = "left";
      ctx.font = "italic 10px system-ui";
      ctx.fillText(d.genes[j].id, 0, 0, top - 26);
      ctx.restore();
      const category = d.genes[j].category;
      if (category !== "Unassigned") {
        ctx.fillStyle = D.category_colors?.[category] || "#75968f";
        ctx.fillRect(x + 1, top - 7, Math.max(1, colWidth - 2), 4);
      }
    }
    ctx.restore();
    ctx.save();
    ctx.beginPath();
    ctx.rect(0, top, left, height - top);
    ctx.clip();
    for (let a = firstRow; a < lastRow; a++) {
      const g = d.genomes[view.rows[a]],
        y = top + a * rh - sy;
      ctx.fillStyle = "#254e56";
      ctx.font = "11px system-ui";
      ctx.textAlign = "left";
      ctx.fillText(g.sample || g.id, 14, y + 18, left - 28);
      ctx.fillStyle = "#789099";
      ctx.font = "9px system-ui";
      ctx.fillText(
        (g.status === "imported"
          ? "Imported classifications"
          : g.status === "assessed"
            ? isHMM(d)
              ? "Current HMM results"
              : "Current annotation"
            : "Not assessed") +
          " · completeness " +
          percent(g.completeness_percent),
        14,
        y + 32,
        left - 25,
      );
      ctx.strokeStyle = "#e3ebed";
      ctx.beginPath();
      ctx.moveTo(0, y + rh);
      ctx.lineTo(left, y + rh);
      ctx.stroke();
    }
    ctx.restore();
    ctx.fillStyle = "#789099";
    ctx.font = "10px system-ui";
    ctx.textAlign = "left";
    ctx.fillText("SAMPLE / COMPLETENESS", 14, top - 16);
    ctx.strokeStyle = "#d9e4e6";
    ctx.beginPath();
    ctx.moveTo(left, 0);
    ctx.lineTo(left, height);
    ctx.moveTo(0, top);
    ctx.lineTo(width, top);
    ctx.stroke();
  }
  function render() {
    const d = current();
    view = filterView(d, options());
    E("count").textContent =
      `${fmt(view.rows.length)} samples × ${fmt(view.cols.length)} ${isHMM(d) ? "components" : "genes"}`;
    E("stat-genes").textContent = fmt(d.genes.length);
    E("unit-label").textContent = isHMM(d)
      ? "HMM components in selected genus"
      : "Genes in selected genus";
    E("stat-assessed").textContent = d.genomes.filter(
      (g) => g.status === "assessed" || g.status === "imported",
    ).length;
    E("matrix").setAttribute(
      "aria-label",
      `${G[active].label}: ${view.rows.length} samples by ${view.cols.length} genes. Use arrow keys and Enter to inspect individual cells.`,
    );
    const empty = !view.rows.length || !view.cols.length;
    E("empty").hidden = !empty;
    scroller.hidden = empty;
    E("empty").textContent = !d.genes.length
      ? d.unavailable_reason ||
        "This genus qualifies by completeness, but current named-gene annotations are unavailable. Complete or refresh its annotation to populate this comparison."
      : "No samples or genes match these filters.";
    E("export-svg").disabled = empty;
    E("export-png").disabled = empty;
    E("export-tsv").disabled = empty;
    hideTip();
    cellCursor = null;
    if (!empty) resize();
  }
  function select(index) {
    active = index;
    scroller.scrollLeft = 0;
    scroller.scrollTop = 0;
    E("genes").value = "";
    E("genomes").value = "";
    E("state").value = "";
    E("variable").checked = false;
    E("evidence").hidden = true;
    const d = current(),
      item = G[active];
    E("active-name").textContent = item.label;
    E("active-note").textContent =
      (item.best_completeness === null || item.best_completeness === undefined
        ? isHMM(d)
          ? "Saved HMM comparison"
          : "Saved annotation comparison"
        : "Best saved completeness " + percent(item.best_completeness)) +
      " · " +
      d.genomes.length +
      " sample rows · " +
      (isHMM(d)
        ? "PathwayGenie HMM component evidence"
        : "Bakta / source annotations");
    ["annotation", "hmm"].forEach((value) =>
      E("basis-" + value).setAttribute(
        "aria-selected",
        String(value === basis),
      ),
    );
    E("view-note").textContent = d.note || "";
    E("state-filter-label").textContent = isHMM(d)
      ? "Components with a call"
      : "Genes with a call";
    E("category-label").textContent = isHMM(d)
      ? "Pathway group"
      : "Functional category";
    E("query-label").textContent = isHMM(d)
      ? "Find a target / component"
      : "Find a gene";
    E("genes").placeholder = isHMM(d)
      ? "e.g. trpA or aspartokinase"
      : "e.g. hisG or rpl";
    E("export-status").hidden = true;
    const states = new Set(d.matrix.flatMap((r) => r.map((c) => c.state)));
    E("state").innerHTML =
      '<option value="">All statuses</option>' +
      Object.keys(LABELS)
        .filter((s) => states.has(s))
        .map((s) => `<option value="${s}">${labelFor(d, s)}</option>`)
        .join("");
    const legendStates = isHMM(d)
      ? [
          "Detected",
          "Candidate hit",
          "Not detected",
          "Not assayed",
          "Not assessed",
          "Bin not recovered",
        ]
      : [
          "Detected",
          "Pseudogene",
          "Putative",
          "Not detected",
          "Not assessed",
          "Bin not recovered",
          "Outside Bakta scope",
          ...["Functional", "Absent"].filter((s) => states.has(s)),
        ];
    E("state-legend").innerHTML =
      '<span class="legend-label">' +
      (isHMM(d) ? "HMM status" : "Gene status") +
      "</span>" +
      legendStates
        .filter((s) => states.has(s))
        .map(
          (s) =>
            `<span class="legend-item" title="${escape(helpFor(d, s))}"><i class="swatch ${["Not assessed", "Putative"].includes(s) ? "hatch" : ""}" style="background-color:${COLORS[s]}"></i>${escape(labelFor(d, s))}</span>`,
        )
        .join("");
    const exclusions = d.excluded_components || [];
    E("assay-limitations").hidden = !exclusions.length;
    E("assay-summary").textContent =
      exclusions.length + " components excluded: assay limitations";
    E("assay-list").innerHTML =
      "<table><thead><tr><th>Component</th><th>Sample</th><th>Reason</th></tr></thead><tbody>" +
      exclusions
        .flatMap((gene) =>
          gene.reasons.map(
            (r) =>
              "<tr><td>" +
              escape(gene.id) +
              "</td><td>" +
              escape(r.sample) +
              "</td><td>" +
              escape(r.reason) +
              "</td></tr>",
          ),
        )
        .join("") +
      "</tbody></table>";
    const cats = [...new Set(d.genes.map((g) => g.category))].sort(),
      assigned = cats.filter((c) => c !== "Unassigned");
    E("category-control").hidden = !assigned.length;
    E("category-legend").hidden = !assigned.length;
    E("category-legend").innerHTML =
      '<span class="legend-label">' +
      (isHMM(d) ? "Pathway group" : "Functional category") +
      "</span>" +
      assigned
        .map(
          (c) =>
            `<span class="legend-item"><i class="swatch" style="background-color:${D.category_colors?.[c] || "#75968f"}"></i>${escape(c)}</span>`,
        )
        .join("");
    E("category").innerHTML =
      '<option value="">All categories</option>' +
      cats.map((c) => `<option>${escape(c)}</option>`).join("");
    E("category-note").textContent = assigned.length
      ? isHMM(d)
        ? "Pathway groups come from the saved HMM component definitions; columns are library components, not gene-name matches."
        : "Functional categories are supplied by the source table or panel; the strip above the matrix marks category groups."
      : "Functional categories were not supplied. Cells are coloured by gene status; “Unassigned” does not describe gene presence or function.";
    E("basis-annotation").textContent =
      D.mode === "curated-table" ? "Curated source table" : "Bakta annotations";
    listTaxa();
    render();
  }
  function locate(event) {
    const rect = canvas.getBoundingClientRect(),
      x = event.clientX - rect.left,
      y = event.clientY - rect.top;
    const a = Math.floor((y - geom.top + scroller.scrollTop) / geom.rh),
      b = Math.floor((x - geom.left + scroller.scrollLeft) / colWidth);
    return {
      i: y >= geom.top && a >= 0 && a < view.rows.length ? view.rows[a] : null,
      j: x >= geom.left && b >= 0 && b < view.cols.length ? view.cols[b] : null,
    };
  }
  canvas.addEventListener("pointermove", (event) => {
    const { i, j } = locate(event);
    if (i !== null && j !== null) {
      cellCursor = { i, j };
      tooltip(cellInfo(current(), i, j), event);
    } else if (j !== null) {
      const g = current().genes[j];
      tooltip(
        {
          title: g.id,
          rows: [
            ["Product", g.product || "Not supplied"],
            [
              "Category",
              g.category === "Unassigned" ? "Not supplied" : g.category,
            ],
            ["Type", g.type],
          ],
        },
        event,
      );
    } else if (i !== null) {
      const g = current().genomes[i];
      tooltip(
        {
          title: g.sample || g.id,
          rows: [
            ["Completeness", percent(g.completeness_percent)],
            ["Contamination", percent(g.contamination_percent)],
            ["Annotation", g.annotation_note || g.status],
          ],
        },
        event,
      );
    } else hideTip();
  });
  canvas.addEventListener("pointerleave", hideTip);
  canvas.addEventListener("click", (event) => {
    const { i, j } = locate(event);
    if (i !== null && j !== null) pin(i, j);
  });
  canvas.addEventListener("keydown", (event) => {
    if (event.key === "Escape") {
      hideTip();
      E("evidence").hidden = true;
      return;
    }
    if (
      !view.rows.length ||
      !view.cols.length ||
      !["ArrowLeft", "ArrowRight", "ArrowUp", "ArrowDown", "Enter"].includes(
        event.key,
      )
    )
      return;
    event.preventDefault();
    let a = cellCursor ? view.rows.indexOf(cellCursor.i) : 0,
      b = cellCursor ? view.cols.indexOf(cellCursor.j) : 0;
    if (event.key === "ArrowLeft") b--;
    if (event.key === "ArrowRight") b++;
    if (event.key === "ArrowUp") a--;
    if (event.key === "ArrowDown") a++;
    a = Math.max(0, Math.min(view.rows.length - 1, a));
    b = Math.max(0, Math.min(view.cols.length - 1, b));
    cellCursor = { i: view.rows[a], j: view.cols[b] };
    pin(cellCursor.i, cellCursor.j);
  });
  scroller.addEventListener("scroll", () => {
    hideTip();
    draw();
  });
  window.addEventListener("resize", () => {
    if (!scroller.hidden) resize();
  });
  ["genes", "genomes", "state", "category", "variable"].forEach((id) =>
    E(id).addEventListener("input", render),
  );
  E("taxon-search").addEventListener("input", listTaxa);
  E("taxa").addEventListener("click", (event) => {
    const button = event.target.closest("[data-genus]");
    if (button) select(Number(button.dataset.genus));
  });
  E("reset").onclick = () => select(active);
  E("zoom-in").onclick = () => {
    colWidth = Math.min(32, colWidth + 2);
    render();
  };
  E("zoom-out").onclick = () => {
    colWidth = Math.max(4, colWidth - 2);
    render();
  };
  E("fit").onclick = () => {
    colWidth = Math.max(
      2,
      Math.min(
        32,
        (scroller.clientWidth - geom.left - 20) / Math.max(1, view.cols.length),
      ),
    );
    render();
  };
  function filenameStem() {
    return (
      G[active].label.replace(/[^A-Za-z0-9_-]+/g, "_") +
      "_" +
      (basis === "hmm" ? "PathwayGenie_HMM" : "Bakta_annotations") +
      "_gene_content"
    );
  }
  function download(content, type, suffix, stem = filenameStem()) {
    const blob =
        content instanceof Blob ? content : new Blob([content], { type }),
      url = URL.createObjectURL(blob),
      anchor = document.createElement("a");
    anchor.href = url;
    anchor.download = stem + "." + suffix;
    anchor.click();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }
  E("export-tsv").onclick = () =>
    download(
      tsvExport(current(), view),
      "text/tab-separated-values;charset=utf-8",
      "tsv",
    );
  E("export-svg").onclick = () =>
    download(
      svgExport(
        current(),
        view,
        G[active].label +
          " / " +
          (basis === "hmm" ? "PathwayGenie HMMs" : "Bakta annotations"),
      ),
      "image/svg+xml;charset=utf-8",
      "svg",
    );
  E("export-png").onclick = async () => {
    const stem = filenameStem(),
      figure = svgExport(
        current(),
        view,
        G[active].label +
          " / " +
          (basis === "hmm" ? "PathwayGenie HMMs" : "Bakta annotations"),
      ),
      status = E("export-status");
    E("export-png").disabled = true;
    try {
      status.hidden = false;
      status.textContent = "Rendering the complete filtered matrix as PNG…";
      const blob = await pngBlob(figure);
      download(blob, "image/png", "png", stem);
      status.textContent =
        "PNG exported. Very wide matrices are automatically scaled; SVG preserves editable detail.";
    } catch (error) {
      status.hidden = false;
      status.textContent = error.message || "PNG export failed; use SVG.";
    } finally {
      E("export-png").disabled = !view.rows.length || !view.cols.length;
    }
  };
  ["annotation", "hmm"].forEach(
    (value) =>
      (E("basis-" + value).onclick = () => {
        basis = value;
        select(active);
      }),
  );
  if (D.selection?.length) {
    E("selection-audit").hidden = false;
    E("audit").innerHTML =
      "<table><thead><tr><th>Genus / bin</th><th>Best completeness</th><th>Included</th><th>Reason</th></tr></thead><tbody>" +
      D.selection
        .map(
          (s) =>
            `<tr><td>${escape(s.bin.replace(/_/g, " "))}</td><td>${percent(s.best_completeness)}</td><td>${s.included ? "Yes" : "No"}</td><td>${escape(s.reason)}</td></tr>`,
        )
        .join("") +
      "</tbody></table>";
  }
  select(0);
})();
