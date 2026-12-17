/* Site interactions and demo result rendering */

const SITE_REPO_URL = "https://github.com/J-Amei/soil-16s-amplicon-workflow";

function esc(value) {
  return String(value ?? "")
    .replaceAll("&", "&amp;")
    .replaceAll("<", "&lt;")
    .replaceAll(">", "&gt;")
    .replaceAll('"', "&quot;")
    .replaceAll("'", "&#39;");
}

function fmtP(p) {
  if (p === null || p === undefined || p === "" || Number.isNaN(Number(p))) return "—";
  const n = Number(p);
  if (n === 0) return "< 1e-300";
  if (n < 0.001) return n.toExponential(2).replace("e-", "e−");
  if (n < 0.01) return n.toFixed(4);
  return n.toFixed(3);
}

function fmtNum(x, digits = 2) {
  if (x === null || x === undefined || Number.isNaN(Number(x))) return "—";
  return Number(x).toFixed(digits);
}

function sigClass(sig) {
  const s = String(sig || "").trim();
  if (s === "***") return "sig high";
  if (s === "**" || s === "*") return "sig mid";
  return "sig";
}

function sigBadge(sig) {
  const s = String(sig || "ns").trim();
  return `<span class="${sigClass(s)}">${esc(s || "ns")}</span>`;
}

function setText(id, text) {
  const node = document.getElementById(id);
  if (node) node.textContent = text || "";
}

function renderKpis(containerId, kpis) {
  const box = document.getElementById(containerId);
  if (!box) return;
  box.innerHTML = (kpis || []).map(k => `<div class="kpi"><b>${esc(k.value)}</b><span>${esc(k.label)}</span></div>`).join("");
}

function renderAlpha(containerId, alpha) {
  const box = document.getElementById(containerId);
  if (!box || !alpha) return;
  const groups = alpha.groups || [];
  const metrics = alpha.metrics || [];
  const rows = groups.map(g => {
    const means = (alpha.means || {})[g] || {};
    return `<tr><td><strong>${esc(g)}</strong></td>${metrics.map(m => `<td class="num">${fmtNum(means[m], m === "Simpson" ? 3 : 2)}</td>`).join("")}</tr>`;
  }).join("");
  const pRow = metrics.map(m => {
    const kw = (alpha.kw || {})[m];
    return `<td class="num">${kw ? `${fmtP(kw.p)} ${sigBadge(kw.sig)}` : "—"}</td>`;
  }).join("");
  box.innerHTML = `<div class="table-wrap"><table class="data"><thead><tr><th>分组</th>${metrics.map(m => `<th class="num">${esc(m)}</th>`).join("")}</tr></thead>` +
    `<tbody>${rows}<tr><td><strong>Kruskal-Wallis P</strong></td>${pRow}</tr></tbody></table></div>`;
}

function renderPermanova(containerId, permanova, isSoil = false) {
  const box = document.getElementById(containerId);
  if (!box || !permanova) return;
  const rows = permanova.map(row => {
    const label = row.label || row.term || "";
    const r2raw = Number(row.r2);
    const r2pct = isSoil ? r2raw : (r2raw <= 1 ? r2raw * 100 : r2raw);
    return `<tr><td><strong>${esc(label)}</strong></td><td class="num">${row.df ?? "—"}</td>` +
      `<td class="num">${Number.isFinite(r2pct) ? r2pct.toFixed(1) + "%" : "—"}</td>` +
      `<td class="num">${row.f === null || row.f === undefined || Number.isNaN(Number(row.f)) ? "—" : fmtNum(row.f, 2)}</td>` +
      `<td class="num">${fmtP(row.p)}</td><td>${row.sig ? sigBadge(row.sig) : "—"}</td></tr>`;
  }).join("");
  box.innerHTML = `<div class="table-wrap"><table class="data"><thead><tr><th>${isSoil ? "因素 / 模型" : "项"}</th><th class="num">Df</th><th class="num">R²</th><th class="num">F</th><th class="num">P</th><th>显著性</th></tr></thead><tbody>${rows}</tbody></table></div>`;
}

function renderPhylum(containerId, rows, columns) {
  const box = document.getElementById(containerId);
  if (!box || !rows) return;
  const body = rows.map(r => `<tr><td><strong>${esc(r.phylum)}</strong></td>${columns.map(c => `<td class="num">${fmtNum(r[c.key], 1)}%</td>`).join("")}</tr>`).join("");
  box.innerHTML = `<div class="table-wrap"><table class="data"><thead><tr><th>门水平</th>${columns.map(c => `<th class="num">${esc(c.label)}</th>`).join("")}</tr></thead><tbody>${body}</tbody></table></div>`;
}

function renderFigures(containerId, figures, extraClass = "") {
  const box = document.getElementById(containerId);
  if (!box || !figures) return;
  box.innerHTML = figures.map(f => `<figure class="figure-card" data-full="${esc(f.file)}" data-caption="${esc(f.title)}">` +
    `<img src="${esc(f.file)}" alt="${esc(f.title)}" loading="lazy"><figcaption>${esc(f.title)}</figcaption></figure>`).join("");
  box.querySelectorAll(".figure-card").forEach(card => {
    card.addEventListener("click", () => openLightbox(card.dataset.full, card.dataset.caption));
  });
}

function renderRunBadges(containerId, run, extra = []) {
  const box = document.getElementById(containerId);
  if (!box) return;
  const tags = [];
  if (run) {
    if (run.layout) tags.push(run.layout === "paired" ? "Paired-end" : run.layout);
    if (run.method) tags.push(run.method);
    if (run.strip_left !== undefined) tags.push(`Strip ${run.strip_left}/${run.strip_right} bp`);
    if (run.maxee !== undefined) tags.push(`MaxEE ${run.maxee}`);
    if (run.taxonomy) tags.push(run.taxonomy);
    if (run.rarefaction) tags.push(`Rarefy ${Number(run.rarefaction).toLocaleString()}`);
  }
  extra.forEach(x => tags.push(x));
  box.innerHTML = tags.map(t => `<span class="badge">${esc(t)}</span>`).join("");
}

function renderCra(D) {
  if (!D) return;
  setText("cra-title", D.title);
  setText("cra-subtitle", D.subtitle);
  setText("cra-note", D.note);
  const source = document.getElementById("cra-source");
  if (source) { source.href = D.source; source.textContent = `数据来源：${D.source_label}`; }
  renderRunBadges("cra-run-badges", D.run);
  renderKpis("cra-kpis", D.kpis);
  renderAlpha("cra-alpha", D.alpha);
  renderPermanova("cra-permanova", D.permanova, false);

  const pairBox = document.getElementById("cra-pairwise");
  if (pairBox && D.pairwise_permanova) {
    pairBox.innerHTML = `<div style="font-size:12.5px;color:var(--muted);margin-bottom:6px">两两 PERMANOVA P 值：</div>` +
      D.pairwise_permanova.map(x => `<span class="badge" style="margin:0 6px 6px 0">${esc(x.pair)}：P = ${fmtP(x.p)}</span>`).join("");
  }

  renderPhylum("cra-phylum", D.phylum, [
    { key: "KO", label: "KO (%)" }, { key: "OE", label: "OE (%)" }, { key: "WT", label: "WT (%)" }
  ]);
  renderFigures("cra-figures", D.figures);

  const cards = document.getElementById("cra-edger-cards");
  if (cards && D.edger) {
    cards.innerHTML = D.edger.map(x => `<div class="mini-card"><div class="pair">${esc(x.pair)}</div><b>${x.total} 个</b><span>富集 ${x.enriched} · 减少 ${x.depleted}（FDR &lt; 0.05）</span></div>`).join("");
  }

  const select = document.getElementById("edger-pair");
  const all = D.edger_all_sig || [];
  const pairs = [...new Set(all.map(x => x.pair))];
  if (select) {
    select.innerHTML = `<option value="all">所有比较组</option>` + pairs.map(p => `<option value="${esc(p)}">${esc(p)}</option>`).join("");
  }
  const search = document.getElementById("edger-search");
  const tbody = document.getElementById("edger-tbody");
  const count = document.getElementById("edger-count");
  function drawTable() {
    if (!tbody) return;
    const q = (search?.value || "").trim().toLowerCase();
    const pair = select?.value || "all";
    const filtered = all.filter(x => (pair === "all" || x.pair === pair) && (!q || `${x.asv} ${x.genus} ${x.pair}`.toLowerCase().includes(q)));
    tbody.innerHTML = filtered.map(x => {
      const dirHtml = x.log2fc >= 0 ? `<span class="badge green">富集</span>` : `<span class="badge red">减少</span>`;
      return `<tr><td><code>${esc(x.pair)}</code></td><td><strong>${esc(x.asv)}</strong></td><td>${esc(x.genus)}</td><td class="num">${fmtNum(x.log2fc, 2)}</td><td class="num">${fmtP(x.fdr)}</td><td>${dirHtml}</td></tr>`;
    }).join("") || `<tr><td colspan="6" style="color:var(--muted)">没有匹配的结果</td></tr>`;
    if (count) count.textContent = `显示 ${filtered.length} / 共 ${all.length} 个显著 ASV`;
  }
  if (search) search.addEventListener("input", drawTable);
  if (select) select.addEventListener("change", drawTable);
  drawTable();

  const gw = document.getElementById("cra-genus-wilcox");
  if (gw && D.genus_wilcoxon) {
    const counts = D.genus_wilcoxon.counts || [];
    gw.innerHTML = `<strong>属水平 Wilcoxon（microeco）：</strong>共检验 ${D.genus_wilcoxon.tested} 个属；FDR &lt; 0.05 显著属数：` + counts.map(c => `${esc(c.comparison)} = ${c.significant}`).join("；") + "。";
  }
}

function renderSoil(D) {
  if (!D) return;
  setText("soil-title", D.title);
  setText("soil-subtitle", D.subtitle);
  setText("soil-note", D.note);
  const source = document.getElementById("soil-source");
  if (source) { source.href = D.source; source.textContent = `数据来源：${D.source_label}`; }
  renderRunBadges("soil-run-badges", D.run, ["Bulk soil", "Rhizosphere", "Endophyte", "CK / NPK / NPKS", "CC / RC"]);
  renderKpis("soil-kpis", D.kpis);
  renderAlpha("soil-alpha", D.alpha);
  renderPermanova("soil-permanova", D.permanova, true);
  renderPhylum("soil-phylum", D.phylum, [
    { key: "Bulk", label: "Bulk soil (%)" }, { key: "Rhizo", label: "Rhizosphere (%)" }, { key: "Endo", label: "Endophyte (%)" }
  ]);
  renderFigures("soil-figures", D.figures, "two");

  const diffBox = document.getElementById("soil-diff");
  if (diffBox && D.diff) {
    diffBox.innerHTML = D.diff.map(item => {
      const rows = (item.top || []).map(x => `<tr><td>${esc(x.genus)}</td><td>${esc(x.group)}</td><td class="num">${fmtNum(x.log2fc, 2)}</td><td class="num">${fmtP(x.fdr)}</td></tr>`).join("");
      return `<div class="panel" style="padding:18px"><h3 style="font-size:16px">${esc(item.comparison)}</h3>` +
        `<p style="font-size:13px;margin-bottom:8px">共 <strong>${item.total}</strong> 个差异属（FDR &lt; 0.05），展示最显著的 8 个：</p>` +
        `<div class="table-wrap"><table class="data"><thead><tr><th>属</th><th>富集组</th><th class="num">log2FC</th><th class="num">FDR</th></tr></thead><tbody>${rows}</tbody></table></div></div>`;
    }).join("");
  }
}

function openLightbox(src, caption) {
  const box = document.getElementById("lightbox");
  if (!box) return;
  const img = document.getElementById("lightbox-img");
  const cap = document.getElementById("lightbox-caption");
  if (img) { img.src = src; img.alt = caption || ""; }
  if (cap) cap.textContent = caption || "";
  box.classList.add("open");
  document.body.style.overflow = "hidden";
}

function closeLightbox() {
  const box = document.getElementById("lightbox");
  if (!box) return;
  box.classList.remove("open");
  document.body.style.overflow = "";
}

document.addEventListener("DOMContentLoaded", () => {
  if (SITE_REPO_URL) {
    document.querySelectorAll("#repo-link-footer").forEach(a => { a.href = SITE_REPO_URL; a.target = "_blank"; a.rel = "noopener"; });
  }

  const lightbox = document.getElementById("lightbox");
  if (lightbox) {
    lightbox.addEventListener("click", e => { if (e.target === lightbox) closeLightbox(); });
  }
  document.addEventListener("keydown", e => { if (e.key === "Escape") closeLightbox(); });

  if (window.DEMO_DATA) {
    renderCra(window.DEMO_DATA.cra);
    renderSoil(window.DEMO_DATA.soil);
  }
});
