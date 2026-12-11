// Smoke test of the playground's WebAssembly module in Node, run by CI
// before deploying: node playground/smoke.mjs path/to/fluxome_wasm.wasm
// It drives the module exactly as site/worker.js does, on e_coli_core,
// and checks cobrapy's reference values.
import { readFileSync } from 'node:fs';
import { gzipSync } from 'node:zlib';

const [wasmPath] = process.argv.slice(2);
const { instance } = await WebAssembly.instantiate(readFileSync(wasmPath), {});
const w = instance.exports;
const enc = new TextEncoder();
const dec = new TextDecoder();

function call(fn, bytes) {
  const ptr = bytes.length ? w.alloc(bytes.length) >>> 0 : 0;
  if (bytes.length) new Uint8Array(w.memory.buffer, ptr, bytes.length).set(bytes);
  w[fn](ptr, bytes.length);
  if (bytes.length) w.dealloc(ptr, bytes.length);
  const [outPtr, outLen] = new Uint32Array(w.memory.buffer, w.result_ptr() >>> 0, 2);
  const out = new Uint8Array(w.memory.buffer, outPtr, outLen).slice();
  w.dealloc(outPtr, outLen);
  return JSON.parse(dec.decode(out));
}
const load = (name, bytes) => call('load', new Uint8Array([...enc.encode(name), 0, ...bytes]));
const run = (request) => call('dispatch', enc.encode(JSON.stringify(request)));
function check(cond, what, got) {
  if (!cond) {
    console.error(`FAIL ${what}: ${JSON.stringify(got)}`);
    process.exit(1);
  }
  console.log(`ok   ${what}`);
}
const close = (a, b, tol = 1e-6) => Math.abs(a - b) < tol;

const data = new URL('../crates/fluxome/tests/data/', import.meta.url);
check(run({ action: 'version' }).version, 'version', run({ action: 'version' }));
for (const [name, bytes] of [
  ['e_coli_core.xml', readFileSync(new URL('e_coli_core.xml', data))],
  ['e_coli_core.json.gz', gzipSync(readFileSync(new URL('e_coli_core.json', data)))],
  ['e_coli_core.json', readFileSync(new URL('e_coli_core.json', data))],
]) {
  const m = load(name, bytes);
  check(m.ok && m.reactions.length === 95 && m.genes.length === 137, `load ${name}`, m.error ?? m.reactions?.length);
}
const fba = run({ action: 'fba' });
check(fba.ok && close(fba.objective, 0.8739215), 'fba growth 0.8739215', fba.objective ?? fba.error);
const pfba = run({ action: 'pfba' });
check(pfba.ok && close(pfba.total, 518.42209, 1e-4), 'pfba total flux 518.42209', pfba.total ?? pfba.error);
const fva = run({ action: 'fva', fraction: 0.9 });
check(fva.ok && fva.ranges.length === 95 && fva.ranges.every(([lo, hi]) => lo <= hi + 1e-9), 'fva ranges', fva.error);
const del = run({ action: 'deletions' });
const gapA = del.ok && del.deletions.find((d) => d.id === 'b1779');
check(gapA && (gapA.objective === null || Math.abs(gapA.objective) < 1e-6), 'gapA (b1779) is lethal', gapA ?? del.error);
const env = run({ action: 'envelope', target: 'EX_ac_e', points: 10 });
check(env.ok && env.points.length === 10, 'envelope of acetate', env.error);
const qc = run({ action: 'check' });
check(qc.ok && qc.findings.length > 0, 'quality check', qc.error);
const anaerobic = run({ action: 'fba', edits: { bounds: { EX_o2_e: [0, 1000] } } });
check(anaerobic.ok && close(anaerobic.objective, 0.2116629, 1e-5), 'anaerobic growth 0.2116629', anaerobic.objective ?? anaerobic.error);
const ko = run({ action: 'fba', edits: { genes: ['b1779'] } });
check(!ko.ok || Math.abs(ko.objective) < 1e-6, 'gapA knockout', ko);
const bad = run({ action: 'fba', edits: { bounds: { NOPE: [0, 1] } } });
check(!bad.ok && /NOPE/.test(bad.error), 'unknown reaction is an error', bad);
const garbage = load('model.xml', enc.encode('<not sbml'));
check(!garbage.ok, 'an unreadable file is an error', garbage);
const still = run({ action: 'fba' });
check(still.ok && close(still.objective, 0.8739215), 'the loaded model survives a failed load', still);
// inputs that once crashed the module (a trap, not an error)
const plusInf = run({ action: 'fba', edits: { bounds: { EX_glc__D_e: [1e300, 1e300] } } });
check(!plusInf.ok && /inf/.test(plusInf.error), 'a lower bound of +inf is an error', plusInf);
const manyPoints = run({ action: 'envelope', edits: {}, target: 'EX_ac_e', points: 1e15 });
check(!manyPoints.ok && /points/.test(manyPoints.error), 'too many envelope points is an error', manyPoints);
const free = run({ action: 'fva', fraction: 0, edits: { bounds: { EX_glc__D_e: [-1e300, 1000], EX_o2_e: [-1e300, 1000] } } });
check(free.ok && free.ranges.flat().every((x) => typeof x === 'number'), 'FVA ranges are numbers (±1e300 for unbounded)', free.error);
console.log('playground smoke test passed');
