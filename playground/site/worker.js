// Runs fluxome's WebAssembly module off the page's thread, so the page
// stays responsive while an analysis runs. Messages: {id, type: 'load',
// name, bytes} and {id, type: 'run', request}; answers {id, result, ms}.
// If the module traps (a bug), the worker reports it and reloads the last
// model into a fresh instance, so the page keeps working.

const encoder = new TextEncoder();
const decoder = new TextDecoder();
let wasm = null;
let lastModel = null;
// one compile, shared by every (re)start
const compiled = WebAssembly.compileStreaming(fetch('fluxome_wasm.wasm'));

async function start() {
  wasm = (await WebAssembly.instantiate(await compiled, {})).exports;
}
const started = start();

function call(fn, bytes) {
  const ptr = bytes.length ? wasm.alloc(bytes.length) >>> 0 : 0;
  if (bytes.length) new Uint8Array(wasm.memory.buffer, ptr, bytes.length).set(bytes);
  try {
    wasm[fn](ptr, bytes.length);
  } finally {
    if (bytes.length) wasm.dealloc(ptr, bytes.length);
  }
  const [outPtr, outLen] = new Uint32Array(wasm.memory.buffer, wasm.result_ptr() >>> 0, 2);
  const out = new Uint8Array(wasm.memory.buffer, outPtr, outLen).slice();
  wasm.dealloc(outPtr, outLen);
  return JSON.parse(decoder.decode(out));
}

function loadBytes(name, bytes) {
  const buf = new Uint8Array(name.length * 3 + 1 + bytes.length);
  const { written } = encoder.encodeInto(name, buf);
  buf[written] = 0;
  buf.set(bytes, written + 1);
  return call('load', buf.subarray(0, written + 1 + bytes.length));
}

self.onmessage = async ({ data }) => {
  const { id, type } = data;
  const t0 = performance.now();
  let result;
  try {
    await started;
    if (type === 'load') {
      result = loadBytes(data.name, new Uint8Array(data.bytes));
      if (result.ok) lastModel = { name: data.name, bytes: new Uint8Array(data.bytes) };
    } else {
      result = call('dispatch', encoder.encode(JSON.stringify(data.request)));
    }
  } catch (err) {
    result = { ok: false, error: `fluxome crashed: ${err.message}. This is a bug; please report it.` };
    try {
      await start();
      if (lastModel) loadBytes(lastModel.name, lastModel.bytes);
    } catch (_) {
      // the next message reports the failure
    }
  }
  self.postMessage({ id, result, ms: performance.now() - t0 });
};

started.then(
  () => self.postMessage({ id: 0, result: { ok: true, ...call('dispatch', encoder.encode('{"action":"version"}')) } }),
  (err) => self.postMessage({ id: 0, result: { ok: false, error: `could not load fluxome_wasm.wasm: ${err.message}` } }),
);
