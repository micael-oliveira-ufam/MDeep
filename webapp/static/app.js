const $ = (sel, el = document) => el.querySelector(sel);
const $$ = (sel, el = document) => [...el.querySelectorAll(sel)];

// Campos de forca empacotados nesta imagem GROMACS e os modelos de agua com
// .itp disponivel para cada um - evita uma combinacao que o pdb2gmx rejeita.
const FORCE_FIELDS = [
  { id: "amber99sb-ildn", label: "AMBER99SB-ILDN (recommended for proteins)" },
  { id: "amber99sb",      label: "AMBER99SB" },
  { id: "amber03",        label: "AMBER03" },
  { id: "amber99",        label: "AMBER99" },
  { id: "amber96",        label: "AMBER96" },
  { id: "amber94",        label: "AMBER94" },
  { id: "amberGS",        label: "AMBER99SB + Garcia-Sanbonmatsu (disordered)" },
  { id: "oplsaa",         label: "OPLS-AA/L" },
  { id: "charmm27",       label: "CHARMM27" },
  { id: "gromos54a7",     label: "GROMOS 54A7 (united-atom)" },
  { id: "gromos53a6",     label: "GROMOS 53A6 (united-atom)" },
  { id: "gromos53a5",     label: "GROMOS 53A5 (united-atom)" },
  { id: "gromos45a3",     label: "GROMOS 45A3 (united-atom)" },
  { id: "gromos43a2",     label: "GROMOS 43A2 (united-atom)" },
  { id: "gromos43a1",     label: "GROMOS 43A1 (united-atom)" },
  { id: "charmm36-jul2022", label: "CHARMM36 (jul 2022) — protein only, no GAFF2 ligand" },
];

const WATER_LABELS = {
  tip3p: "TIP3P (3-site)", tip4p: "TIP4P (4-site)", tip4pew: "TIP4P-Ew (4-site, PME)",
  tip5p: "TIP5P (5-site)", tip5pe: "TIP5P-Ewald", tips3p: "TIPS3P (CHARMM)",
  spc: "SPC (3-site)", spce: "SPC/E (3-site)",
};
const WATER_POR_FF = {
  "amber99sb-ildn": ["tip3p", "tip4p", "tip4pew", "tip5p", "spc", "spce"],
  "amber99sb":      ["tip3p", "tip4p", "tip4pew", "tip5p", "spc", "spce"],
  "amber03":        ["tip3p", "tip4p", "tip4pew", "tip5p", "spc", "spce"],
  "amber99":        ["tip3p", "tip4p", "tip4pew", "tip5p", "spc", "spce"],
  "amber96":        ["tip3p", "tip4p", "tip4pew", "tip5p", "spc", "spce"],
  "amber94":        ["tip3p", "tip4p", "tip4pew", "tip5p", "spc", "spce"],
  "amberGS":        ["tip3p", "tip4p", "tip4pew", "tip5p", "spc", "spce"],
  "oplsaa":         ["tip3p", "tip4p", "tip4pew", "tip5p", "tip5pe", "spc", "spce"],
  "charmm27":       ["tip3p", "tips3p", "tip4p", "tip5p", "spc", "spce"],
  "gromos54a7":     ["spc", "spce", "tip3p", "tip4p"],
  "gromos53a6":     ["spc", "spce", "tip3p", "tip4p"],
  "gromos53a5":     ["spc", "spce", "tip3p", "tip4p"],
  "gromos45a3":     ["spc", "spce", "tip3p", "tip4p"],
  "gromos43a2":     ["spc", "spce", "tip3p", "tip4p"],
  "gromos43a1":     ["spc", "spce", "tip3p", "tip4p"],
  "charmm36-jul2022": ["tip3p", "tip4p", "tip4pew", "tip5p", "spc", "spce"],
};

function popularCamposDeForca() {
  const selFF = $("#ff");
  selFF.innerHTML = FORCE_FIELDS.map(f => `<option value="${f.id}">${f.label}</option>`).join("");
  selFF.value = "amber99sb-ildn";

  function atualizarAgua(preferida) {
    const opcoes = WATER_POR_FF[selFF.value] || ["tip3p", "spc", "spce"];
    const selAgua = $("#water");
    selAgua.innerHTML = opcoes.map(w => `<option value="${w}">${WATER_LABELS[w] || w}</option>`).join("");
    selAgua.value = opcoes.includes(preferida) ? preferida : opcoes[0];
  }
  atualizarAgua("tip3p");
  selFF.addEventListener("change", () => atualizarAgua("tip3p"));
}
popularCamposDeForca();

const COR_FUNDO = "#0b1220";
const CORES = ["#60a5fa", "#34d399", "#fbbf24", "#f87171", "#c084fc"];

let jobsCache = {};
let ultimosJobs = [];
let resultadosAbertos = null;
let abaAtiva = {};
const chartInstances = {};
const ultimoPctRenderizado = {};
let ultimaAssinaturaLista = "";
let palcos = [];           // stages NGL dos resultados (destruidos ao trocar de aba)
let palcoInicial = null;   // stage NGL da pre-visualizacao do formulario
let inspecao = null;       // resposta de /api/inspect
let fonteInspecao = null;  // {file} ou {code} usado na inspecao

// ----------------------------- Utilidades -------------------------------------
const raf2 = () => new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r)));

function badgeClasse(rep) {
  if (rep.done) return "concluido";
  if (rep.running) return "rodando";
  if (rep.paused) return "pausado";
  return "";
}
function badgeTexto(rep) {
  if (rep.done) return t("badge.done");
  if (rep.running) return t("badge.running");
  if (rep.paused) return t("badge.paused");
  return t("badge.queued");
}
function rotuloEtapa(stage) {
  const chave = `stage.${stage}`;
  const traduzido = t(chave);
  return traduzido === chave ? stage : traduzido;
}
function fmtData(iso) {
  try { return new Date(iso).toLocaleString(idiomaAtual === "pt" ? "pt-BR" : "en-US"); } catch { return iso; }
}
function ligandeAtual() {
  const v = ($("#ligand").value || "").trim().toUpperCase();
  return /^[A-Z0-9]{3}$/.test(v) ? v : "";
}
function modoAtual() {
  return document.querySelector('input[name="mode"]:checked').value;
}

// ----------------------------- Modo de interacao --------------------------------
function atualizarModo() {
  const modo = modoAtual();
  const hints = {
    auto: "mode.hintAuto", ligand: "mode.hintLigand",
    "protein-protein": "mode.hintPP", apo: "mode.hintApo",
  };
  $("#mode-hint").textContent = t(hints[modo]);
  $("#ligand-fields").classList.toggle("hidden", !(modo === "auto" || modo === "ligand"));
  atualizarChainsHidden();
}

$$('input[name="mode"]').forEach(r => r.addEventListener("change", atualizarModo));

// ----------------------------- Inspecao do PDB ------------------------------------
$("#btn-inspect").addEventListener("click", inspecionar);

async function inspecionar() {
  const msg = $("#inspect-msg");
  msg.textContent = "";
  const file = $("#pdb_file").files[0];
  const code = $("#pdb_code").value.trim();
  if (!file && !code) { msg.textContent = t("inspect.needFile"); return; }
  const fd = new FormData();
  if (file) fd.append("pdb_file", file); else fd.append("pdb_code", code);
  try {
    const resp = await fetch("/api/inspect", { method: "POST", body: fd });
    const data = await resp.json();
    if (!resp.ok) { msg.textContent = data.error || t("err.inspectNetwork"); return; }
    inspecao = data;
    fonteInspecao = file ? { file } : { code: code.toUpperCase() };
    renderInspecao(data);
    msg.textContent = t("inspect.done", { n: data.cadeias.length });
    await desenharInicial();
  } catch (e) {
    msg.textContent = t("err.inspectNetwork");
  }
}

function renderInspecao(d) {
  $("#inspect-result").classList.remove("hidden");
  const tab = $("#chains-table");
  if (!d.cadeias.length) {
    tab.innerHTML = `<p class="vazio">${t("inspect.noChains")}</p>`;
  } else {
    tab.innerHTML = d.cadeias.map(c => `
      <label class="chain-row">
        <input type="checkbox" class="chain-check" value="${c.id}" checked>
        <span class="chain-id">${c.id}</span>
        <span class="chain-meta">${c.residuos} ${t("inspect.residues")} · ${c.atomos} ${t("inspect.atoms")}</span>
      </label>`).join("");
    $$(".chain-check").forEach(cb => cb.addEventListener("change", atualizarChainsHidden));
  }
  const lig = $("#ligands-list");
  lig.innerHTML = d.ligantes.length
    ? d.ligantes.map(l => `
        <button type="button" class="chip" data-lig="${l.nome}">
          <b>${l.nome}</b> <small>${l.atomos} ${t("inspect.atoms")}</small> · ${t("inspect.useLigand")}
        </button>`).join("")
    : `<p class="vazio">${t("inspect.noLigands")}</p>`;
  $$(".chip", lig).forEach(b => b.addEventListener("click", () => {
    $("#ligand").value = b.dataset.lig;
    desenharInicial();
  }));
  atualizarChainsHidden();
}

function atualizarChainsHidden() {
  const todas = $$(".chain-check");
  const marcadas = $$(".chain-check:checked").map(c => c.value);
  $("#chains_hidden").value = (todas.length === 0 || marcadas.length === todas.length) ? "" : marcadas.join(",");
}

$("#ligand").addEventListener("change", () => { if (inspecao) desenharInicial(); });

// Pre-visualizacao da estrutura de partida, ainda no formulario: mostra a
// proteina em cartoon e o ligante escolhido em bola-e-bastao.
async function desenharInicial() {
  if (!inspecao || !fonteInspecao) return;
  if (palcoInicial) { try { palcoInicial.dispose(); } catch (e) {} palcoInicial = null; }
  const el = $("#viewer-start");
  el.innerHTML = "";
  await raf2();
  try {
    const stage = new NGL.Stage("viewer-start", { backgroundColor: COR_FUNDO });
    palcoInicial = stage;
    const fonte = fonteInspecao.file ? fonteInspecao.file : `rcsb://${fonteInspecao.code}`;
    const comp = await stage.loadFile(fonte, { ext: "pdb" });
    comp.addRepresentation("cartoon", { color: "chainindex" });
    const lig = ligandeAtual();
    if (lig) comp.addRepresentation("ball+stick", { sele: `[${lig}]` });
    comp.autoView();
    $("#viewer-start").closest(".viewer-wrap").classList.remove("hidden");
  } catch (e) {
    el.innerHTML = `<p class="vazio">${t("results.loadFail", { err: e })}</p>`;
  }
}

// ----------------------------- Envio do formulario -------------------------------
$("#form-novo").addEventListener("submit", async (ev) => {
  ev.preventDefault();
  const btn = $("#btn-iniciar");
  const erro = $("#msg-erro");
  erro.textContent = "";

  const modo = modoAtual();
  const ph = parseFloat(document.querySelector('input[name="ph"]').value);
  if (!(ph >= 0 && ph <= 14)) { erro.textContent = t("err.phRange"); return; }
  if (!$("#pdb_file").files[0] && !$("#pdb_code").value.trim()) { erro.textContent = t("err.noPdb"); return; }
  if (modo === "ligand" && !ligandeAtual()) { erro.textContent = t("err.ligandCode"); return; }
  if ($("#ff").value.startsWith("charmm36") && (modo === "ligand" || modo === "auto")) {
    erro.textContent = t("err.charmmLigand");
    return;
  }
  if (inspecao && $$(".chain-check").length) {
    const n = $$(".chain-check:checked").length;
    if (n === 0) { erro.textContent = t("err.chainsNeeded"); return; }
    if (modo === "protein-protein" && n !== 2) { erro.textContent = t("err.pp2chainsSelected", { n }); return; }
  }

  btn.disabled = true;
  btn.textContent = t("btn.starting");
  try {
    const fd = new FormData(ev.target);
    if (modo === "ligand" || modo === "auto") fd.set("ligand", ligandeAtual());
    const resp = await fetch("/api/jobs", { method: "POST", body: fd });
    const data = await resp.json();
    if (!resp.ok) { erro.textContent = data.error || t("err.createFail"); return; }
    await fetchJobs();
    abrirResultados(data.id);
  } catch (e) {
    erro.textContent = t("err.network", { err: e });
  } finally {
    btn.disabled = false;
    btn.textContent = t("btn.start");
  }
});

// ----------------------------- Lista de jobs -----------------------------------
async function fetchJobs() {
  const resp = await fetch("/api/jobs");
  const jobs = await resp.json();
  ultimosJobs = jobs;
  jobsCache = Object.fromEntries(jobs.map(j => [j.id, j]));
  renderJobs(jobs);
  if (resultadosAbertos && jobsCache[resultadosAbertos]) {
    await atualizarResultadosSeNecessario(resultadosAbertos);
  }
}

function renderJobs(jobs) {
  const el = $("#lista-jobs");
  if (!jobs.length) {
    el.innerHTML = `<p class="vazio">${t("list.empty")}</p>`;
    ultimaAssinaturaLista = "";
    return;
  }
  // Reconstroi o HTML so quando a estrutura muda (job novo, n. de replicas);
  // o progresso atualiza so o conteudo, para nao derrubar um botao no meio do clique.
  const estrutura = jobs.map(j => `${j.id}:${j.replicas}`).join("|") + "|" + idiomaAtual;
  if (estrutura !== ultimaAssinaturaLista) {
    ultimaAssinaturaLista = estrutura;
    el.innerHTML = jobs.map(jobCardHtml).join("");
    jobs.forEach(job => {
      job.reps.forEach((rep, idx) => {
        const n = idx + 1;
        const pausarBtn = $(`#pausar-${job.id}-${n}`);
        const retomarBtn = $(`#retomar-${job.id}-${n}`);
        if (pausarBtn) pausarBtn.onclick = () => acaoReplica(job.id, n, "pause");
        if (retomarBtn) retomarBtn.onclick = () => acaoReplica(job.id, n, "resume");
      });
      const verBtn = $(`#ver-${job.id}`);
      if (verBtn) verBtn.onclick = () => abrirResultados(job.id);
    });
  }

  jobs.forEach(job => {
    job.reps.forEach((rep, idx) => {
      const n = idx + 1;
      const fill = $(`#pf-${job.id}-${n}`);
      const badge = $(`#badge-${job.id}-${n}`);
      const label = $(`#label-${job.id}-${n}`);
      const acoes = $(`#acoes-${job.id}-${n}`);
      const cls = badgeClasse(rep);
      if (fill) { fill.style.width = `${rep.pct}%`; fill.className = `progress-fill ${cls}`; }
      if (badge) { badge.textContent = badgeTexto(rep); badge.className = `badge ${cls}`; }
      if (label) label.textContent = t("list.replicaLabel", { n, seed: rep.seed, stage: rotuloEtapa(rep.stage) });
      if (acoes) {
        const nuncaComecou = rep.stage === "fila" || rep.stage === "iniciando";
        const estado = rep.running ? "run" : rep.done ? "done" : (nuncaComecou ? "queued" : "paused");
        const novo = botoesReplica(job.id, n, rep, nuncaComecou);
        if (acoes.dataset.estado !== estado) {
          acoes.dataset.estado = estado;
          acoes.innerHTML = novo;
          const pausarBtn = $(`#pausar-${job.id}-${n}`, acoes);
          const retomarBtn = $(`#retomar-${job.id}-${n}`, acoes);
          if (pausarBtn) pausarBtn.onclick = () => acaoReplica(job.id, n, "pause");
          if (retomarBtn) retomarBtn.onclick = () => acaoReplica(job.id, n, "resume");
        }
      }
    });
  });
}

function botoesReplica(jobId, n, rep, nuncaComecou) {
  if (rep.running) return `<button class="btn small warn" id="pausar-${jobId}-${n}">${t("btn.pause")}</button>`;
  if (rep.done) return "";
  return `<button class="btn small ok" id="retomar-${jobId}-${n}">${nuncaComecou ? t("btn.startNow") : t("btn.resume")}</button>`;
}

function jobCardHtml(job) {
  const ligante = job.ligand ? `· <b>${job.ligand}</b>` : `· ${t("list.ligandNone")}`;
  const reps = job.reps.map((rep, idx) => {
    const n = idx + 1;
    const cls = badgeClasse(rep);
    const nuncaComecou = rep.stage === "fila" || rep.stage === "iniciando";
    const estado = rep.running ? "run" : rep.done ? "done" : (nuncaComecou ? "queued" : "paused");
    return `
      <div class="rep-row">
        <div class="rep-row-head">
          <span class="rep-label" id="label-${job.id}-${n}">${t("list.replicaLabel", { n, seed: rep.seed, stage: rotuloEtapa(rep.stage) })}</span>
          <span class="badge ${cls}" id="badge-${job.id}-${n}">${badgeTexto(rep)}</span>
          <div class="rep-actions" id="acoes-${job.id}-${n}" data-estado="${estado}">${botoesReplica(job.id, n, rep, nuncaComecou)}</div>
        </div>
        <div class="progress-bar"><div class="progress-fill ${cls}" id="pf-${job.id}-${n}" style="width:${rep.pct}%"></div></div>
      </div>`;
  }).join("");

  return `
    <article class="job-card">
      <div class="job-head">
        <div>
          <b class="job-title">${job.protein_label || job.id}</b>
          <div class="job-meta">${fmtData(job.created_at)} · ${job.replicas} ${t("list.replicas")} ${ligante}</div>
        </div>
        <button class="btn small ghost" id="ver-${job.id}">${t("btn.viewResults")}</button>
      </div>
      ${reps}
    </article>`;
}

async function acaoReplica(jobId, n, acao) {
  await fetch(`/api/jobs/${jobId}/replicas/${n}/${acao}`, { method: "POST" });
  fetchJobs();
}

// ----------------------------- Painel de resultados ------------------------------
async function abrirResultados(jobId) {
  resultadosAbertos = jobId;
  $("#resultados-painel").classList.remove("hidden");
  $("#resultado-titulo").textContent = jobsCache[jobId]?.protein_label || jobId;
  $("#resultados-painel").scrollIntoView({ behavior: "smooth", block: "start" });
  await renderAbas(jobId);
}

$("#fechar-resultados").addEventListener("click", () => {
  resultadosAbertos = null;
  pararTerminal();
  destruirPalcos();
  $("#resultados-painel").classList.add("hidden");
});

async function renderAbas(jobId) {
  const job = jobsCache[jobId] || await (await fetch(`/api/jobs/${jobId}`)).json();
  const abasEl = $("#abas-replicas");
  const n = job.replicas;
  const botoes = [];
  for (let i = 1; i <= n; i++) botoes.push(i);
  abaAtiva[jobId] = abaAtiva[jobId] || botoes[0];

  abasEl.innerHTML = botoes.map(i =>
    `<button class="tab ${abaAtiva[jobId] === i ? "ativa" : ""}" data-aba="${i}">${t("results.replica", { n: i })}</button>`
  ).join("") + (n > 1 ? `<button class="tab ${abaAtiva[jobId] === "compare" ? "ativa" : ""}" data-aba="compare">${t("tabs.compare")}</button>` : "");

  $$(".tab", abasEl).forEach(b => {
    b.onclick = () => {
      const v = b.dataset.aba === "compare" ? "compare" : parseInt(b.dataset.aba, 10);
      abaAtiva[jobId] = v;
      renderAbas(jobId);
    };
  });

  const conteudo = $("#conteudo-replica");
  conteudo.innerHTML = `<p class="vazio">${t("results.loading")}</p>`;
  if (abaAtiva[jobId] === "compare") {
    await renderComparacao(jobId);
  } else {
    await renderReplica(jobId, abaAtiva[jobId]);
  }
}

async function atualizarResultadosSeNecessario(jobId) {
  const job = jobsCache[jobId];
  const aba = abaAtiva[jobId];
  if (aba === undefined) return;
  // Re-renderiza (e recria visualizadores/graficos) so quando a ETAPA muda;
  // recriar o WebGL a cada poll esgota os contextos e deixa a tela preta.
  const chave = `${jobId}:${aba}:${idiomaAtual}`;
  let marcador;
  if (aba === "compare") {
    marcador = job.reps.map(r => `${r.stage}:${r.done}`).join(",");
  } else {
    const rep = job.reps[aba - 1];
    marcador = rep ? `${rep.stage}:${rep.done}:${rep.running}` : "0";
  }
  if (ultimoPctRenderizado[chave] === marcador) return;
  ultimoPctRenderizado[chave] = marcador;
  await renderAbas(jobId);
}

async function renderReplica(jobId, n) {
  const conteudo = $("#conteudo-replica");
  const rep = (jobsCache[jobId]?.reps || [])[n - 1];
  pararTerminal();
  destruirPalcos();
  if (!rep) {
    conteudo.innerHTML = `<p class="vazio">${t("results.notReady", { n, stage: "—" })}</p>`;
    return;
  }
  const semResultados = rep.pct === 0 && !rep.running;
  const base = `/api/jobs/${jobId}/replicas/${n}/file/`;
  const job = jobsCache[jobId];
  const lig = job.ligand || "";

  conteudo.innerHTML = `
    <section class="result-block">
      <h3>${t("view.start")}</h3>
      <div id="viewer-inicial" class="viewer"><p class="vazio">${t("results.loading")}</p></div>
    </section>
    <section class="result-block">
      <h3>${t("terminal.title")}</h3>
      <pre id="terminal-log" class="terminal">${t("terminal.waiting")}</pre>
    </section>
    <div id="area-resultados"></div>`;
  iniciarTerminal(jobId, n, rep.done);

  const imgs = await (await fetch(`/api/jobs/${jobId}/replicas/${n}/images`)).json();
  if (imgs.estrutura_inicial) {
    await montarVisor("viewer-inicial", base, "estrutura_inicial.pdb", lig, false);
  } else {
    $("#viewer-inicial").innerHTML = `<p class="vazio">${t("results.noStart")}</p>`;
  }

  if (semResultados) {
    $("#area-resultados").innerHTML = `<p class="vazio">${t("results.notReady", { n, stage: rotuloEtapa(rep.stage) })}</p>`;
    return;
  }

  const report = await (await fetch(`/api/jobs/${jobId}/replicas/${n}/report`)).json();
  const grid = imgs.images.length
    ? `<div class="imagens-grid">${imgs.images.map(name =>
        `<img src="${base}${name}" data-full="${base}${name}" title="${name}" alt="${name}">`).join("")}</div>`
    : `<p class="vazio">${t("results.noCharts")}</p>`;

  const links = [];
  links.push(`<a class="btn small primary" href="/api/jobs/${jobId}/replicas/${n}/download">${t("btn.downloadAll")}</a>`);
  if (imgs.pdf) links.push(`<a class="btn small ok" href="${base}relatorio_analise.pdf" target="_blank">${t("results.pdf")}</a>`);
  if (imgs.mmpbsa_text) links.push(`<a class="btn small ghost" href="${base}FINAL_RESULTS_MMPBSA.csv" target="_blank">${t("results.mmpbsaCsv")}</a>`);

  const blocoTraj = imgs.trajetoria ? `
    <div class="viewer-controles">
      <button type="button" id="btn-play-traj" class="btn small">${t("btn.play")}</button>
      <label class="traj-tempo">
        <span id="traj-label">—</span>
        <input type="range" id="traj-slider" min="0" max="0" value="0" step="1">
      </label>
      <button type="button" id="btn-gravar-webm" class="btn small ghost">${t("btn.exportWebm")}</button>
      <button type="button" id="btn-gravar-mp4" class="btn small ghost">${t("btn.exportMp4")}</button>
      <span id="msg-gravacao" class="hint"></span>
    </div>` : "";

  $("#area-resultados").innerHTML = `
    <section class="result-block">
      <h3>${t("view.result")} ${imgs.trajetoria ? `· ${t("view.trajectory")}` : ""}</h3>
      <div id="viewer-final" class="viewer"></div>
      ${blocoTraj}
    </section>
    <section class="result-block">
      <h3>${t("graphs.title")}</h3>
      ${grid}
    </section>
    <section class="result-block">
      <h3>${t("report.title")} ${imgs.mmpbsa_text ? t("report.withMmpbsa") : ""}</h3>
      <div class="links-row">${links.join("")}</div>
      <div class="relatorio">${report.html}</div>
    </section>`;

  $$(".imagens-grid img", conteudo).forEach(img => {
    img.onclick = () => abrirLightbox(img.dataset.full);
  });

  if (imgs.trajetoria) {
    await montarVisorTrajetoria(base, lig, imgs.traj_dt_ps, job.params?.md_ns);
  } else if (imgs.structure) {
    await montarVisor("viewer-final", base, imgs.structure, lig, false);
  } else {
    $("#viewer-final").innerHTML = `<p class="vazio">${t("results.noStructure")}</p>`;
  }
}

// ----------------------------- Visualizador (NGL) -------------------------------
function destruirPalcos() {
  palcos.forEach(s => { try { s.dispose(); } catch (e) { /* ja destruido */ } });
  palcos = [];
}

async function montarVisor(elId, base, arquivo, lig, comTrajetoria) {
  await raf2();
  const el = document.getElementById(elId);
  if (!el) return null;
  try {
    const stage = new NGL.Stage(elId, { backgroundColor: COR_FUNDO });
    palcos.push(stage);
    const comp = await stage.loadFile(`${base}${arquivo}`, { ext: "pdb", asTrajectory: comTrajetoria });
    comp.addRepresentation("cartoon", { color: "chainindex" });
    if (lig) comp.addRepresentation("ball+stick", { sele: `[${lig}]` });
    comp.autoView();
    return { stage, comp };
  } catch (e) {
    el.innerHTML = `<p class="vazio">${t("results.loadFail", { err: e })}</p>`;
    return null;
  }
}

async function montarVisorTrajetoria(base, lig, dtPs, mdNs) {
  await raf2();
  const el = document.getElementById("viewer-final");
  if (!el) return;
  try {
    const stage = new NGL.Stage("viewer-final", { backgroundColor: COR_FUNDO });
    palcos.push(stage);
    const comp = await stage.loadFile(`${base}trajetoria_visual.pdb`, { ext: "pdb", asTrajectory: true });
    comp.addRepresentation("cartoon", { color: "chainindex" });
    if (lig) comp.addRepresentation("ball+stick", { sele: `[${lig}]` });
    comp.autoView();
    // O GROMACS grava o tempo real de cada quadro na linha TITLE ("t= 10.00000"):
    // usa esse valor, que e exato, e nao uma estimativa pelo passo.
    let tempos = null;
    try {
      const texto = await (await fetch(`${base}trajetoria_visual.pdb`)).text();
      tempos = [...texto.matchAll(/^TITLE.*?t=\s*([-\d.]+)/gm)].map(m => parseFloat(m[1]));
      if (!tempos.length) tempos = null;
    } catch (e) {
      tempos = null;
    }
    configurarTrajetoria(stage, comp, tempos, dtPs, mdNs);
  } catch (e) {
    el.innerHTML = `<p class="vazio">${t("results.loadFail", { err: e })}</p>`;
  }
}

// Barra de tempo: acompanha o quadro atual e permite arrastar para qualquer
// instante, com o tempo real em ns de cada quadro.
function configurarTrajetoria(stage, comp, tempos, dtPs, mdNs) {
  const trajComp = comp.addTrajectory();
  const traj = trajComp.trajectory;
  const player = new NGL.TrajectoryPlayer(traj, { step: 1, timeout: 120, mode: "loop" });
  traj.player = player;

  const btnPlay = document.getElementById("btn-play-traj");
  const slider = document.getElementById("traj-slider");
  const rotulo = document.getElementById("traj-label");
  const btnWebm = document.getElementById("btn-gravar-webm");
  const btnMp4 = document.getElementById("btn-gravar-mp4");
  const msg = document.getElementById("msg-gravacao");

  const formatarTempo = (i) => {
    const n = traj.frameCount || 1;
    const fimNs = Number(mdNs || 0).toFixed(3);
    if (tempos && tempos[i] !== undefined) {
      return `${t("video.timeLabel")}: ${(tempos[i] / 1000).toFixed(3)} ns / ${fimNs} ns`;
    }
    if (dtPs) return `${t("video.timeLabel")}: ${((i * dtPs) / 1000).toFixed(3)} ns / ${fimNs} ns`;
    return `${t("video.timeLabel")}: ${i + 1} / ${n}`;
  };
  const atualizarBarra = (i) => {
    if (slider) slider.value = String(i);
    if (rotulo) rotulo.textContent = formatarTempo(i);
  };

  const ajustarMaximo = () => {
    if (slider) slider.max = String(Math.max(0, (traj.frameCount || 1) - 1));
  };
  ajustarMaximo();
  traj.signals.countChanged.add(ajustarMaximo);
  traj.signals.frameChanged.add(atualizarBarra);
  atualizarBarra(0);

  if (slider) {
    slider.addEventListener("input", () => {
      player.pause();
      if (btnPlay) btnPlay.textContent = t("btn.play");
      traj.setFrame(parseInt(slider.value, 10));
    });
  }

  let tocando = false;
  if (btnPlay) {
    btnPlay.onclick = () => {
      tocando = !tocando;
      if (tocando) { player.play(); btnPlay.textContent = t("btn.pausePlay"); }
      else { player.pause(); btnPlay.textContent = t("btn.play"); }
    };
  }

  // Exportacao: grava o canvas do NGL durante uma volta completa
  // (MediaRecorder + captureStream, no navegador). MP4 so funciona em
  // navegadores que gravam esse formato (Chrome/Edge recentes).
  const gravar = (formato, botao) => gravarVideo(stage, traj, player, botao, msg, formato, [btnWebm, btnMp4]);
  if (btnWebm) btnWebm.onclick = () => gravar("webm", btnWebm);
  if (btnMp4) {
    const suporta = typeof MediaRecorder !== "undefined" &&
      ["video/mp4;codecs=avc1", "video/mp4"].some(x => MediaRecorder.isTypeSupported(x));
    if (!suporta) {
      btnMp4.disabled = true;
      btnMp4.title = t("video.noMp4");
    } else {
      btnMp4.onclick = () => gravar("mp4", btnMp4);
    }
  }
}

function gravarVideo(stage, traj, player, botao, msgEl, formato, botoes) {
  const canvas = stage.viewer.renderer.domElement;
  if (typeof MediaRecorder === "undefined" || !canvas.captureStream) {
    msgEl.textContent = t("video.noRecorder");
    return;
  }
  const candidatos = formato === "mp4"
    ? ["video/mp4;codecs=avc1", "video/mp4"]
    : ["video/webm;codecs=vp9", "video/webm;codecs=vp8", "video/webm"];
  const mime = candidatos.find(x => MediaRecorder.isTypeSupported(x));
  if (!mime) { msgEl.textContent = t("video.noMp4"); return; }

  const stream = canvas.captureStream(25);
  const gravador = new MediaRecorder(stream, { mimeType: mime });
  const pedacos = [];
  gravador.ondataavailable = (ev) => { if (ev.data && ev.data.size) pedacos.push(ev.data); };
  gravador.onstop = () => {
    const blob = new Blob(pedacos, { type: mime.split(";")[0] });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = `trajetoria.${formato}`;
    document.body.appendChild(a);
    a.click();
    a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 15000);
    botoes.forEach(b => { if (b) b.disabled = false; });
    botao.textContent = formato === "mp4" ? t("btn.exportMp4") : t("btn.exportWebm");
    msgEl.textContent = t("video.done");
  };

  const total = traj.frameCount;
  let ultimoQuadro = -1;
  const aoMudarQuadro = (indice) => {
    if (indice < ultimoQuadro) {  // voltou ao inicio: uma volta completa gravada
      traj.signals.frameChanged.remove(aoMudarQuadro);
      player.pause();
      gravador.stop();
    }
    ultimoQuadro = indice;
  };
  traj.signals.frameChanged.add(aoMudarQuadro);

  botoes.forEach(b => { if (b) b.disabled = true; });
  botao.disabled = false;
  botao.textContent = t("btn.recording");
  msgEl.textContent = t("video.recordingMsg", { n: total });
  traj.setFrame(0);
  gravador.start();
  player.play();
}

function abrirLightbox(src) {
  const box = document.createElement("div");
  box.className = "lightbox";
  box.innerHTML = `<img src="${src}" alt="">`;
  box.onclick = () => box.remove();
  document.body.appendChild(box);
}

function idSeguro(s) {
  return s.replace(/[^a-zA-Z0-9_-]/g, "_");
}

async function renderComparacao(jobId) {
  pararTerminal();
  destruirPalcos();
  const conteudo = $("#conteudo-replica");
  const data = await (await fetch(`/api/jobs/${jobId}/compare`)).json();
  const metricas = Object.keys(data);
  if (!metricas.length) {
    conteudo.innerHTML = `<p class="vazio">${t("results.compareNoData")}</p>`;
    return;
  }
  conteudo.innerHTML = metricas.map(m =>
    `<h3>${t("metric." + m.replace(".xvg", ""))}</h3><canvas class="chart-metric" id="chart-${idSeguro(m)}"></canvas>`
  ).join("");

  metricas.forEach((m) => {
    const ctx = $(`#chart-${idSeguro(m)}`).getContext("2d");
    const datasets = Object.entries(data[m]).map(([label, serie], i) => ({
      label,
      data: serie.x.map((x, i2) => ({ x, y: serie.y[i2] })),
      borderColor: CORES[i % CORES.length],
      backgroundColor: "transparent",
      pointRadius: 0,
      borderWidth: 1.8,
    }));
    const key = `${jobId}:${m}`;
    if (chartInstances[key]) chartInstances[key].destroy();
    chartInstances[key] = new Chart(ctx, {
      type: "line",
      data: { datasets },
      options: {
        responsive: true,
        scales: {
          x: { type: "linear", title: { display: true, text: t("video.timeLabel") } },
          y: { title: { display: true, text: t("metric." + m.replace(".xvg", "")) } },
        },
      },
    });
  });
}

// ----------------------------- Terminal em tempo real ---------------------------
// Sondagem propria (2,5 s) so para o texto do terminal; nunca recria o visualizador.
let terminalTimer = null;

function pararTerminal() {
  if (terminalTimer) { clearInterval(terminalTimer); terminalTimer = null; }
}

async function atualizarTerminal(jobId, n) {
  const pre = document.getElementById("terminal-log");
  if (!pre) { pararTerminal(); return; }
  try {
    const data = await (await fetch(`/api/jobs/${jobId}/replicas/${n}/log`)).json();
    const pertoDoFim = pre.scrollTop + pre.clientHeight >= pre.scrollHeight - 30;
    pre.textContent = data.disponivel
      ? (data.log || t("terminal.empty"))
      : t("terminal.waiting");
    if (pertoDoFim) pre.scrollTop = pre.scrollHeight;
  } catch (e) {
    // falha de rede pontual: mantem o texto anterior
  }
}

function iniciarTerminal(jobId, n, concluida) {
  pararTerminal();
  atualizarTerminal(jobId, n);
  if (concluida) return;
  terminalTimer = setInterval(() => atualizarTerminal(jobId, n), 2500);
}

// ----------------------------- Idioma ---------------------------------------------
$$(".lang-btn").forEach(b => b.addEventListener("click", () => aplicarIdioma(b.dataset.lang)));

document.addEventListener("idioma-mudou", () => {
  ultimaAssinaturaLista = "";
  if (ultimosJobs.length) renderJobs(ultimosJobs);
  atualizarModo();
  if (resultadosAbertos) renderAbas(resultadosAbertos);
});

aplicarIdioma(idiomaAtual);
atualizarModo();

function atualizarInfoApp(info) {
  const el = document.getElementById("app-info");
  if (!el || !info) return;
  el.textContent = `${info.nome} v${info.versao} · ${info.ano} · ${t("footer.updated")}: ${info.ultima_atualizacao} · ${info.instituicao}`;
}
fetch("/api/info").then(r => r.json()).then(atualizarInfoApp).catch(() => {});

// ----------------------------- Loop de atualizacao --------------------------------
fetchJobs();
setInterval(fetchJobs, 4000);
