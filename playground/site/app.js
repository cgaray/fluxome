// The fluxome playground: load a model, set its medium, objective and
// knockouts, and run an analysis. Everything runs in worker.js, in fluxome
// compiled to WebAssembly; nothing leaves the browser.

const $ = (id) => document.getElementById(id);

// ---- the worker ----------------------------------------------------------

let worker;
const pending = new Map();
let nextId = 1;
let lastFile = null; // { name, bytes }: to reload after Stop
function startWorker() {
  worker = new Worker('worker.js');
  worker.onmessage = ({ data }) => {
    if (data.id === 0) {
      $('version').textContent = data.result.ok ? `v${data.result.version}` : 'failed to load';
      if (!data.result.ok) setStatus(data.result.error, true);
      return;
    }
    pending.get(data.id)?.(data);
    pending.delete(data.id);
  };
}
startWorker();

/** Stops a running analysis: a fresh worker, with the model reloaded. */
async function stop() {
  worker.terminate();
  for (const resolve of pending.values()) resolve({ result: { ok: false, stopped: true } });
  pending.clear();
  startWorker();
  if (lastFile) await ask({ type: 'load', name: lastFile.name, bytes: lastFile.bytes.slice(0) });
}
function ask(message, transfer = []) {
  const id = nextId++;
  return new Promise((resolve) => {
    pending.set(id, resolve);
    worker.postMessage({ id, ...message }, transfer);
  });
}

// ---- state ----------------------------------------------------------------

let model = null; // the summary from the worker: reactions, genes, exchanges…
let action = 'fba';
let shown = { columns: [], rows: [] };
let sort = null; // { key, dir }
let busy = false;

// fluxes below this are solver noise: shown as 0, and hidden with the zeros
const ZERO = 1e-6;

const OPTIONS = {
  fba: [],
  pfba: [{ key: 'fraction', label: 'Fraction of optimum', value: '1' }],
  fva: [{ key: 'fraction', label: 'Fraction of optimum', value: '1' }],
  deletions: [{ key: 'target', label: 'Delete', choices: ['genes', 'reactions'], value: 'genes' }],
  envelope: [
    { key: 'target', label: 'Product', value: '', list: true },
    { key: 'points', label: 'Points', value: '20' },
  ],
  check: [],
};
const HIDE_LABEL = { fba: 'hide zeros', pfba: 'hide zeros', fva: 'hide zeros', deletions: 'only affected', envelope: '', check: '' };

// ---- loading a model --------------------------------------------------------

async function open(name, bytes) {
  setStatus(`Reading ${name}…`);
  const copy = bytes.slice(0);
  const { result } = await ask({ type: 'load', name, bytes }, [bytes]);
  if (result.stopped) return setStatus('Stopped');
  if (!result.ok) return setStatus(`Couldn't read ${name}: ${result.error}`, true);
  lastFile = { name, bytes: copy };
  model = result;
  model.index = new Map(model.reactions.map((r, j) => [r.id, j]));
  model.geneSet = new Set(model.genes);
  $('model-name').textContent = model.id || name;
  $('model-name').title = model.name || model.id || name;
  $('model-stats').textContent = `${model.reactions.length} reactions · ${model.metabolites} metabolites · ${model.genes.length} genes`;
  $('reaction-ids').innerHTML = model.reactions.map((r) => `<option value="${esc(r.id)}">`).join('');
  // The model's own objective is shown, and sent only once it's changed:
  // one reaction maximized fits the box; anything else is its placeholder.
  const terms = model.reactions.filter((r) => r.objective !== 0);
  const single = terms.length === 1 && terms[0].objective === 1 && model.maximize;
  model.objectiveText = terms.length
    ? `${model.maximize ? 'maximum' : 'minimum'} of ${terms.map((r) => (r.objective === 1 ? r.id : `${fmt(r.objective)} ${r.id}`)).join(' + ')}`
    : null;
  model.defaultObjective = single ? terms[0].id : '';
  $('objective').value = model.defaultObjective;
  $('objective').placeholder = single ? '' : model.objectiveText ? `the model's ${model.objectiveText}` : 'no objective: enter a reaction';
  $('knockouts').value = '';
  const envelopeTarget = OPTIONS.envelope[0];
  envelopeTarget.value = model.reactions.find((r) => r.id === 'EX_ac_e')?.id ?? model.reactions[model.exchanges[0]]?.id ?? '';
  renderMedium();
  $('setup').hidden = false;
  $('run').disabled = false;
  renderOptions();
  run();
}

async function openPreset() {
  const res = await fetch('e_coli_core.json');
  open('e_coli_core.json', await res.arrayBuffer());
}
$('preset').onclick = openPreset;
openPreset();
$('file').onchange = async (e) => {
  const file = e.target.files[0];
  if (file) open(file.name, await file.arrayBuffer());
  e.target.value = '';
};
let dragDepth = 0;
addEventListener('dragenter', (e) => { e.preventDefault(); dragDepth++; $('drop').hidden = false; });
addEventListener('dragleave', () => { if (--dragDepth <= 0) { dragDepth = 0; $('drop').hidden = true; } });
addEventListener('dragover', (e) => e.preventDefault());
addEventListener('drop', async (e) => {
  e.preventDefault();
  dragDepth = 0;
  $('drop').hidden = true;
  const file = e.dataTransfer.files[0];
  if (file) open(file.name, await file.arrayBuffer());
});

// ---- the medium -------------------------------------------------------------

function renderMedium() {
  const rows = model.exchanges
    .map((j) => model.reactions[j])
    // what the medium provides (uptake allowed) first
    .sort((a, b) => (b.lower < 0) - (a.lower < 0) || a.id.localeCompare(b.id));
  $('medium').innerHTML = rows
    .map((r) => `<span title="${esc(r.name || r.id)}">${esc(r.id)}</span><input data-id="${esc(r.id)}" data-original="${r.lower}" value="${fmtBound(r.lower)}" inputmode="decimal" />`)
    .join('');
  for (const input of $('medium').querySelectorAll('input')) {
    input.oninput = () => input.classList.toggle('changed', parseBound(input.value) !== Number(input.dataset.original));
  }
}
$('reset-medium').onclick = () => {
  for (const input of $('medium').querySelectorAll('input')) {
    input.value = fmtBound(Number(input.dataset.original));
    input.classList.remove('changed');
  }
  run();
};

/** The edits to send with every run, or a message saying what's wrong. */
function edits() {
  const bounds = {};
  for (const input of $('medium').querySelectorAll('input.changed')) {
    const lower = parseBound(input.value);
    if (Number.isNaN(lower)) throw new Error(`${input.dataset.id}: "${input.value}" isn't a number`);
    if (lower >= 1e300) throw new Error(`${input.dataset.id}: the lowest flux can't be +inf`);
    const r = model.reactions[model.index.get(input.dataset.id)];
    bounds[r.id] = [lower, Math.max(lower, r.upper)];
  }
  const genes = [];
  const reactions = [];
  for (const id of $('knockouts').value.split(/[\s,]+/).filter(Boolean)) {
    if (model.geneSet.has(id)) genes.push(id);
    else if (model.index.has(id)) reactions.push(id);
    else throw new Error(`Knock out: no gene or reaction "${id}"`);
  }
  let objective = $('objective').value.trim();
  if (objective && !model.index.has(objective)) throw new Error(`Maximize: no reaction "${objective}"`);
  if (objective === model.defaultObjective) objective = '';
  if (!objective && !model.objectiveText && action !== 'check') throw new Error('This model has no objective: enter a reaction to maximize');
  return { bounds, genes, reactions, objective };
}

// ---- analyses ----------------------------------------------------------------

function renderOptions() {
  $('options').innerHTML = OPTIONS[action]
    .map((o) => o.choices
      ? `<label>${o.label} <select data-key="${o.key}">${o.choices.map((c) => `<option${c === o.value ? ' selected' : ''}>${c}</option>`).join('')}</select></label>`
      : `<label>${o.label} <input data-key="${o.key}" value="${esc(o.value)}"${o.list ? ' list="reaction-ids"' : ''} autocomplete="off" spellcheck="false" /></label>`)
    .join('');
  for (const el of $('options').querySelectorAll('[data-key]')) {
    el.onchange = () => { OPTIONS[action].find((o) => o.key === el.dataset.key).value = el.value; };
  }
  $('nonzero').parentElement.hidden = !HIDE_LABEL[action];
  $('nonzero').nextSibling.textContent = ` ${HIDE_LABEL[action]}`;
}

for (const tab of $('tabs').querySelectorAll('button')) {
  tab.onclick = () => {
    if (busy || tab.dataset.action === action) return;
    for (const t of $('tabs').querySelectorAll('button')) t.classList.toggle('active', t === tab);
    action = tab.dataset.action;
    sort = null;
    renderOptions();
    clearResults();
    if (model) run();
  };
}

async function run() {
  if (!model || busy) return;
  let request;
  try {
    request = { action, edits: edits() };
    for (const o of OPTIONS[action]) {
      request[o.key] = o.choices || o.list ? o.value : Number(o.value.trim() || NaN);
      if (!o.choices && !o.list && !Number.isFinite(request[o.key])) throw new Error(`${o.label}: "${o.value}" isn't a number`);
    }
    if (action === 'envelope' && !request.edits.objective && model.objectiveText && !model.defaultObjective) {
      throw new Error('The envelope needs one reaction to maximize: enter it above');
    }
  } catch (err) {
    clearResults(); // what's shown would no longer match the inputs
    return setStatus(err.message, true);
  }
  busy = true;
  $('run').disabled = true;
  $('stop').hidden = false;
  setStatus('Running…');
  const { result, ms } = await ask({ type: 'run', request });
  busy = false;
  $('run').disabled = false;
  $('stop').hidden = true;
  if (result.stopped) {
    clearResults();
    return setStatus('Stopped');
  }
  if (!result.ok) {
    clearResults();
    // no feasible flux is an answer, not a failure
    if (/infeasible/.test(result.error)) {
      headline([['infeasible', 'no flux satisfies these bounds and knockouts']]);
      return setStatus('');
    }
    return setStatus(result.error, true);
  }
  setStatus(`${request.action === 'fba' ? 'FBA' : $('tabs').querySelector('.active').textContent} in ${ms < 1000 ? `${Math.round(ms)} ms` : `${(ms / 1000).toFixed(1)} s`}`);
  RENDER[action](result, request);
  renderTable();
}
$('run').onclick = run;
$('stop').onclick = stop;
addEventListener('keydown', (e) => {
  if (e.key === 'Enter' && (e.metaKey || e.ctrlKey)) run();
  else if (e.key === 'Enter' && e.target.closest('#setup, #options')) run();
});

const reactionColumns = [
  { key: 'id', label: 'Reaction', cls: 'id' },
  { key: 'name', label: 'Name' },
  { key: 'equation', label: 'Equation', cls: 'eq' },
];

const RENDER = {
  fba(r) {
    headline([[fmt(r.objective), goal()]]);
    fluxTable(r.fluxes);
  },
  pfba(r) {
    headline([[fmt(r.objective), `${objectiveId()}`], [fmt(r.total), 'total flux']]);
    fluxTable(r.fluxes);
  },
  fva(r) {
    headline([]);
    const max = Math.max(1e-9, ...r.ranges.flat().map(Math.abs));
    show(
      [reactionColumns[0], { key: 'min', label: 'Minimum', num: true }, { key: 'max', label: 'Maximum', num: true }, { key: 'range', label: '', bar: true }, reactionColumns[2]],
      model.reactions.map((x, j) => ({ ...x, min: r.ranges[j][0], max: r.ranges[j][1], range: [r.ranges[j][0] / max, r.ranges[j][1] / max], zero: Math.abs(r.ranges[j][0]) < ZERO && Math.abs(r.ranges[j][1]) < ZERO })),
    );
  },
  deletions(r, request) {
    const lethal = r.deletions.filter((d) => d.objective === null || Math.abs(d.relative ?? 0) < 0.01).length;
    headline([[fmt(r.wild_type), 'wild type'], [String(lethal), `lethal of ${r.deletions.length} ${request.target}`]]);
    show(
      [{ key: 'id', label: request.target === 'genes' ? 'Gene' : 'Reaction', cls: 'id' }, { key: 'objective', label: 'Optimum', num: true }, { key: 'relative', label: 'Relative', num: true }, { key: 'bar', label: '', bar: true }],
      r.deletions.map((d) => ({ ...d, zero: d.relative !== null && Math.abs(d.relative - 1) < 1e-6, bar: d.relative ?? 0 })),
    );
  },
  envelope(r, request) {
    headline([]);
    show(
      [{ key: 'x', label: objectiveId(), num: true }, { key: 'min', label: `${request.target} min`, num: true }, { key: 'max', label: `${request.target} max`, num: true }],
      r.points.map((p) => ({ ...p, id: String(p.x) })),
    );
  },
  check(r) {
    headline([[`${Math.round(r.score * 100)}%`, 'score']]);
    show(
      [{ key: 'title', label: 'Check' }, { key: 'verdict', label: '', verdict: true }, { key: 'summary', label: 'Found' }, { key: 'items', label: 'Examples', cls: 'eq' }],
      r.findings.map((f) => ({ ...f, id: f.title, items: f.items.slice(0, 5).join(', ') + (f.items.length > 5 ? `, … (${f.items.length})` : '') })),
    );
  },
};

/** What is optimized, for labels: "maximum of r1", "minimum of 2 r1 + r2". */
function goal() {
  const typed = $('objective').value.trim();
  return typed && typed !== model.defaultObjective ? `maximum of ${typed}` : model.objectiveText ?? `maximum of ${typed}`;
}
function objectiveId() {
  return goal().replace(/^(maximum|minimum) of /, '');
}

function fluxTable(fluxes) {
  const max = Math.max(1e-9, ...fluxes.map(Math.abs));
  show(
    [reactionColumns[0], { key: 'flux', label: 'Flux', num: true }, { key: 'bar', label: '', bar: true }, reactionColumns[2], reactionColumns[1]],
    model.reactions.map((x, j) => ({ ...x, flux: fluxes[j], bar: fluxes[j] / max, zero: Math.abs(fluxes[j]) < ZERO })),
  );
}

// ---- results -------------------------------------------------------------------

function headline(stats) {
  $('headline').innerHTML = stats.map(([value, label]) => `<div class="stat"><div class="value">${esc(value)}</div><div class="label">${esc(label)}</div></div>`).join('');
}
function show(columns, rows) {
  shown = { columns, rows };
  $('table-tools').hidden = false;
}
function clearResults() {
  shown = { columns: [], rows: [] };
  $('headline').innerHTML = '';
  $('table').innerHTML = '';
  $('table-tools').hidden = true;
}

function visibleRows() {
  const needle = $('filter').value.trim().toLowerCase();
  const hide = HIDE_LABEL[action] && $('nonzero').checked;
  let rows = shown.rows.filter((r) => !(hide && r.zero));
  if (needle) rows = rows.filter((r) => [r.id, r.name, r.equation, r.title, r.summary].some((s) => s && String(s).toLowerCase().includes(needle)));
  if (sort) {
    const { key, dir } = sort;
    const value = (r) => (Array.isArray(r[key]) ? r[key][1] - r[key][0] : r[key]);
    rows = [...rows].sort((a, b) => {
      const [x, y] = [value(a), value(b)];
      if (x === y) return 0;
      if (x === null || x === undefined) return 1;
      if (y === null || y === undefined) return -1;
      return (typeof x === 'number' ? x - y : String(x).localeCompare(String(y))) * dir;
    });
  }
  return rows;
}

function renderTable() {
  const rows = visibleRows();
  const { columns } = shown;
  const head = `<thead><tr>${columns.map((c) => `<th data-key="${c.key}" class="${c.num ? 'num' : ''}">${esc(c.label)}${sort?.key === c.key ? (sort.dir > 0 ? ' ↑' : ' ↓') : ''}</th>`).join('')}</tr></thead>`;
  const limit = 2000;
  const body = rows.slice(0, limit).map((r) => `<tr>${columns.map((c) => cell(c, r)).join('')}</tr>`).join('');
  $('table').innerHTML = head + `<tbody>${body}</tbody>`;
  $('count').textContent = `${rows.length} of ${shown.rows.length}${rows.length > limit ? ` (first ${limit} shown)` : ''}`;
  for (const th of $('table').querySelectorAll('th')) {
    th.onclick = () => {
      const key = th.dataset.key;
      sort = sort?.key === key ? (sort.dir > 0 ? { key, dir: -1 } : null) : { key, dir: shown.columns.find((c) => c.key === key).num ? -1 : 1 };
      renderTable();
    };
  }
}

function cell(c, r) {
  const v = r[c.key];
  if (c.verdict) return `<td class="${esc(v)}">${{ Pass: '✓', Warn: '!', Fail: '✗', Info: '·' }[v] ?? ''}</td>`;
  if (c.bar) {
    const [a, b] = Array.isArray(v) ? [Math.min(...v), Math.max(...v)] : [Math.min(0, v ?? 0), Math.max(0, v ?? 0)];
    return `<td class="bar">${barSpan(Math.max(-1, a), Math.min(1, b))}</td>`;
  }
  if (c.num) return `<td class="num">${fmt(v)}</td>`;
  const text = esc(v ?? '');
  return `<td class="${c.cls ?? ''}" title="${text}">${text}</td>`;
}
/** A bar from a to b on [-1, 1], centered at zero. */
function barSpan(a, b) {
  const left = 50 + a * 50;
  return `<i style="left:${left}%;width:${Math.max(0.5, (b - a) * 50)}%"></i>`;
}

$('filter').oninput = renderTable;
$('nonzero').onchange = renderTable;
$('csv').onclick = () => {
  const { columns } = shown;
  const quote = (s) => (/[",\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s);
  // text starting like a formula is quoted, so a spreadsheet won't run it
  const value = (c, r) => {
    const v = Array.isArray(r[c.key]) ? r[c.key].join(' ') : r[c.key] ?? '';
    return typeof v === 'string' && /^[=+\-@\t\r]/.test(v) ? `'${v}` : v;
  };
  const lines = [columns.filter((c) => c.label).map((c) => quote(c.label)).join(','), ...visibleRows().map((r) => columns.filter((c) => c.label).map((c) => quote(String(value(c, r)))).join(','))];
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([lines.join('\n') + '\n'], { type: 'text/csv' }));
  a.download = `${model.id || 'model'}-${action}.csv`;
  a.click();
  URL.revokeObjectURL(a.href);
};

// ---- small things ----------------------------------------------------------------

function setStatus(text, error = false) {
  $('status').textContent = text;
  $('status').className = error ? 'error' : 'muted';
}
function fmt(x) {
  if (x === null || x === undefined) return 'infeasible';
  if (typeof x !== 'number') return String(x);
  if (Math.abs(x) >= 1e300) return x > 0 ? '∞' : '−∞';
  if (Math.abs(x) < ZERO) return '0';
  return Number(x.toPrecision(6)).toString();
}
function fmtBound(x) {
  return Math.abs(x) >= 1e300 ? (x > 0 ? 'inf' : '-inf') : fmt(x);
}
function parseBound(s) {
  const t = s.trim().toLowerCase().replace('−', '-');
  if (/^[+]?(inf|∞)/.test(t)) return 1e300;
  if (/^-(inf|∞)/.test(t)) return -1e300;
  // beyond ±1e300 is infinite, as in the module
  return t === '' ? NaN : Math.max(-1e300, Math.min(1e300, Number(t)));
}
function esc(s) {
  return String(s).replace(/[&<>"]/g, (c) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' })[c]);
}
$('theme').onclick = () => {
  const next = document.documentElement.dataset.theme === 'dark' ? 'light' : 'dark';
  document.documentElement.dataset.theme = next;
  localStorage.setItem('theme', next);
};
