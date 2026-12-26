// Placing a unit on the map of repeats, inside the page. A worker: the page starts it the first time a visitor asks.
//
// It does what scripts/map/place.py does, by the same steps and with the same numbers:
//   1. a unit is read as a circle with no strand (its alphabetically first rotation on either strand);
//   2. if the map has that very unit, that is the answer: "the same unit";
//   3. if not, its words of 3, 4, 5 and 6 bases are counted round the circle, and every unit of the map is compared
//      with it by those counts. Nothing is estimated here: all the units are gone through, as neighbours.py does.
//      The 30 nearest are kept, and with them every unit that would count the new one among its own 30 nearest
//      (the 200 nearest of those at most);
//   4. the new unit is laid base against base along each of those (the measure of alike.py), and the ones 0.8 alike
//      or more are its links. With links: "alike", in the family most links go to. With none: "no relative".
// The chance level is made as place.py makes it: the unit shuffled, and the unit read backwards, placed the same way.
//
// The page sends the sequences of the map's units, the family of each, and for each how near its thirtieth
// neighbour is. No file of this worker's own is fetched until a longer sequence is to be searched for repeats:
// then tandem.py itself is run, in Python built for the browser (Pyodide), from the folder pyodide/ beside this file.
// Pyodide is a module, so the page starts this worker as one: new Worker('placing.js', {type: 'module'}).
'use strict';

const KS = [3, 4, 5, 6];
const WRITTEN = 64;                // alike.py: a unit is written out to at least this many bases, and at least twice
const GAP = 2;                     // alike.py: what a base gained or lost costs; a changed base costs 1
const BATCH = 16;                  // units compared with the map in one pass: each takes 8 bytes for every unit of the map while the pass lasts
const CODE = new Uint8Array(256).fill(4);
CODE[65] = 0; CODE[67] = 1; CODE[71] = 2; CODE[84] = 3;
const LETTER = 'ACGT';

let M = null;                      // the map: useq, uoff, dotk (the line of each unit, see candidates), ufam, n, linked, k, reverse
let COL = null, WIDTH = 0;         // for each word length, the column of each word's strand-less form
let TABLE = null, MASK = 0;        // where each unit of the map is, by a hash of its bases

// ---------------------------------------------------------------- a unit's name and its words
function leastRotation(s) {        // where the alphabetically first rotation of s begins
  const n = s.length;
  let i = 0, j = 1, k = 0;
  while (i < n && j < n && k < n) {
    const a = s.charCodeAt((i + k) % n), b = s.charCodeAt((j + k) % n);
    if (a === b) { k++; continue; }
    if (a > b) i += k + 1; else j += k + 1;
    if (i === j) j++;
    k = 0;
  }
  return Math.min(i, j);
}
function turned(s) { const at = leastRotation(s); return s.slice(at) + s.slice(0, at); }
function otherStrand(s) { let out = ''; for (let i = s.length - 1; i >= 0; i--) out += LETTER[3 - CODE[s.charCodeAt(i)]]; return out; }
function canonical(u) { const a = turned(u), b = turned(otherStrand(u)); return a < b ? a : b; }

function columns() {
  COL = {};
  let off = 0;
  for (const k of KS) {
    const n = 4 ** k, low = new Int32Array(n);
    for (let c = 0; c < n; c++) {
      let rc = 0, x = c;
      for (let j = 0; j < k; j++) { rc = rc * 4 + (3 - x % 4); x = Math.floor(x / 4); }
      low[c] = Math.min(c, rc);
    }
    const keep = Array.from(new Set(low)).sort((a, b) => a - b), where = new Map(keep.map((v, i) => [v, i]));
    COL[k] = new Uint16Array(n);
    for (let c = 0; c < n; c++) COL[k][c] = off + where.get(low[c]);
    off += keep.length;
  }
  WIDTH = off;
}
function words(seq) {              // one unit's row: for each word length, the square roots of the shares of its words
  const p = seq.length, v = new Float64Array(WIDTH);
  for (let i = 0; i < p; i++) {
    let roll = 0;
    for (let j = 0; j < 6; j++) roll = roll * 4 + CODE[seq.charCodeAt((i + j) % p)];
    v[COL[6][roll]]++; v[COL[5][roll >> 2]]++; v[COL[4][roll >> 4]]++; v[COL[3][roll >> 6]]++;
  }
  for (let c = 0; c < WIDTH; c++) v[c] = Math.sqrt(v[c] / p);
  return v;
}

// ---------------------------------------------------------------- the units of the map
function hashOf(bytes, a, b) { let h = 2166136261; for (let i = a; i < b; i++) { h ^= bytes[i]; h = Math.imul(h, 16777619); } return h >>> 0; }
function index() {
  let size = 1;
  while (size < 3 * M.n) size *= 2;
  TABLE = new Int32Array(size).fill(-1); MASK = size - 1;
  for (let u = 0; u < M.n; u++) {
    let at = hashOf(M.useq, M.uoff[u], M.uoff[u + 1]) & MASK;
    while (TABLE[at] >= 0) at = (at + 1) & MASK;
    TABLE[at] = u;
  }
}
const encoder = new TextEncoder(), decoder = new TextDecoder();
function unitOf(u) { return decoder.decode(M.useq.subarray(M.uoff[u], M.uoff[u + 1])); }
function lookup(seq) {             // the unit of the map that is this very sequence, or -1
  const want = encoder.encode(seq);
  let at = hashOf(want, 0, want.length) & MASK;
  for (; TABLE[at] >= 0; at = (at + 1) & MASK) {
    const u = TABLE[at], a = M.uoff[u];
    if (M.uoff[u + 1] - a !== want.length) continue;
    let same = true;
    for (let j = 0; j < want.length; j++) if (M.useq[a + j] !== want[j]) { same = false; break; }
    if (same) return u;
  }
  return -1;
}

// ---------------------------------------------------------------- every unit of the map compared with a few new ones, by their words
function compare(rows) {           // rows: the word rows of the new units. Returns for each the dot product with every unit of the map
  const nq = rows.length, mask = new Uint8Array(WIDTH), start = new Uint32Array(WIDTH + 1);
  for (const row of rows) for (let c = 0; c < WIDTH; c++) if (row[c]) start[c + 1]++;
  for (let c = 0; c < WIDTH; c++) { if (start[c + 1]) mask[c] = 1; start[c + 1] += start[c]; }
  const who = new Uint16Array(start[WIDTH]), weight = new Float64Array(start[WIDTH]), fill = start.slice(0, WIDTH);
  rows.forEach((row, q) => { for (let c = 0; c < WIDTH; c++) if (row[c]) { who[fill[c]] = q; weight[fill[c]++] = row[c]; } });
  const dots = rows.map(() => new Float64Array(M.n));        // in double precision from end to end
  const cnt = new Uint16Array(WIDTH), touched = new Uint16Array(WIDTH), sums = new Float64Array(nq);
  const c3 = COL[3], c4 = COL[4], c5 = COL[5], c6 = COL[6], useq = M.useq, uoff = M.uoff;
  for (let u = 0; u < M.n; u++) {
    const a = uoff[u], p = uoff[u + 1] - a;
    let roll = 0, nt = 0, at = a;
    for (let i = 0; i < p + 5; i++) {
      roll = ((roll << 2) | CODE[useq[at]]) & 4095;
      if (++at === a + p) at = a;
      if (i < 5) continue;
      let col = c6[roll]; if (mask[col] && cnt[col]++ === 0) touched[nt++] = col;
      col = c5[roll >> 2]; if (mask[col] && cnt[col]++ === 0) touched[nt++] = col;
      col = c4[roll >> 4]; if (mask[col] && cnt[col]++ === 0) touched[nt++] = col;
      col = c3[roll >> 6]; if (mask[col] && cnt[col]++ === 0) touched[nt++] = col;
    }
    if (!nt) continue;
    const inv = 1 / p;
    for (let t = 0; t < nt; t++) {
      const col = touched[t], v = Math.sqrt(cnt[col] * inv);
      cnt[col] = 0;
      for (let e = start[col]; e < start[col + 1]; e++) sums[who[e]] += v * weight[e];
    }
    for (let q = 0; q < nq; q++) { if (sums[q]) { dots[q][u] = sums[q]; sums[q] = 0; } }
  }
  return dots;
}
// Which units a new unit is read against is decided on three lines: whether it is among the k nearest, whether a unit of
// the map would count it among its own k nearest, and, of those, whether it is among the nearest M.reverse. place.py does
// these sums in single precision and this script in double, so a unit that lies on a line, to within EDGE, can fall on
// either side. AT_EDGE counts them, for the check that sets the page beside place.py. (The second line is made from a
// distance that the map keeps in single precision; both programs make it from that same number, in double.)
const EDGE = 5e-5;
let AT_EDGE = 0;                   // how many units were that near a line in the last call of candidates()
function candidates(dot, skip) {   // place.py's nearest(): the k nearest, and those that would count the new unit among theirs
  const n = M.n, k = M.k, top = [];                       // top: the k + 1 largest so far, smallest first: one more than is kept, to see how near it came
  const back = [];
  let low = -Infinity;
  AT_EDGE = 0;
  for (let u = 0; u < n; u++) {
    if (u === skip) continue;
    const d = dot[u], line = M.dotk[u];
    if (d > line) back.push(u);
    if (d > line - EDGE && d < line + EDGE) AT_EDGE++;
    if (top.length <= k || d > low) {
      let at = top.length;
      while (at > 0 && dot[top[at - 1]] > d) at--;
      top.splice(at, 0, u);
      if (top.length > k + 1) top.shift();
      low = dot[top[0]];
    }
  }
  if (top.length > k) { if (dot[top[1]] - dot[top[0]] < EDGE) AT_EDGE++; top.shift(); }
  const byDot = (a, b) => dot[b] - dot[a] || a - b;
  if (back.length > M.reverse) { back.sort(byDot); if (dot[back[M.reverse - 1]] - dot[back[M.reverse]] < EDGE) AT_EDGE++; back.length = M.reverse; }
  return Array.from(new Set(top.concat(back))).sort(byDot);
}

// ---------------------------------------------------------------- how alike two units are (alike.py)
function codes(s) { const out = new Uint8Array(s.length); for (let i = 0; i < s.length; i++) out[i] = CODE[s.charCodeAt(i)]; return out; }
function written(c) { const times = Math.max(2, Math.ceil(WRITTEN / c.length)), out = new Uint8Array(times * c.length); for (let t = 0; t < times; t++) out.set(c, t * c.length); return out; }
function reversed(c) { const out = new Uint8Array(c.length); for (let i = 0; i < c.length; i++) out[i] = c[c.length - 1 - i] < 4 ? 3 - c[c.length - 1 - i] : 4; return out; }
let ROOM = [new Int32Array(64), new Int32Array(64)];
function fit(text, pat) {          // bases of text that match when all of it is laid along pat written end to end, on the better strand
  const n = text.length, m = pat.length;
  if (!n || !m) return 0;
  if (ROOM[0].length < m) ROOM = [new Int32Array(2 * m), new Int32Array(2 * m)];
  const w = n + 1, gap = GAP * w;
  let bestSame = -1, bestCost = 0;
  for (const strand of [pat, reversed(pat)]) {
    let prev = ROOM[0], cur = ROOM[1];
    prev.fill(0, 0, m);
    for (let i = 0; i < n; i++) {
      const t = text[i];
      let before = prev[m - 1];
      for (let j = 0; j < m; j++) {
        const d = before + (t === strand[j] && t < 4 ? -1 : w), up = prev[j] + gap;
        before = prev[j];
        cur[j] = d < up ? d : up;
      }
      for (let j = 1; j < m; j++) if (cur[j - 1] + gap < cur[j]) cur[j] = cur[j - 1] + gap;
      if (cur[m - 1] + gap < cur[0]) {
        cur[0] = cur[m - 1] + gap;
        for (let j = 1; j < m && cur[j - 1] + gap < cur[j]; j++) cur[j] = cur[j - 1] + gap;
      }
      const swap = prev; prev = cur; cur = swap;
    }
    let least = prev[0];
    for (let j = 1; j < m; j++) if (prev[j] < least) least = prev[j];
    const cost = Math.floor((least + n) / w), same = cost * w - least;
    if (same > bestSame || (same === bestSame && cost < bestCost)) { bestSame = same; bestCost = cost; }
  }
  return bestSame;
}
function share(a, b) { const text = written(a); return fit(text, b) / text.length; }     // a, b: codes
function round3(x) {               // to three places as Python's round(x, 3): the nearest to the number as it is held, and of two equally near the even one
  const sixteenths = x * 16;       // only an odd number of sixteenths lies exactly half way between two thousandths
  if (Number.isInteger(sixteenths) && Math.abs(sixteenths % 2) === 1) { const low = Math.floor(x * 1000); return (low % 2 === 0 ? low : low + 1) / 1000; }
  return Number(x.toFixed(3));
}

// ---------------------------------------------------------------- one answer for each unit: the same unit, alike, or no relative
function verdict(seq, cand) {      // seq: a unit that is not on the map; cand: the units to read it against, nearest first
  const mine = codes(seq), score = new Float64Array(cand.length), whole = new Uint8Array(cand.length);
  const theirs = (i) => M.useq.subarray(M.uoff[cand[i]], M.uoff[cand[i] + 1]).map((b) => CODE[b]);
  let best = 0, top = -1;
  for (let i = 0; i < cand.length; i++) {
    const other = theirs(i), one = share(mine, other);
    // the smaller of the two shares is the answer. Where the first is under a link and no more than the best so far,
    // the second cannot change the answer, and is left until the unit is to be shown
    if (one < M.linked && one <= top) score[i] = one;
    else { score[i] = Math.min(one, share(other, mine)); whole[i] = 1; }
    if (score[i] > top) { top = score[i]; best = i; }
  }
  let order = [];
  for (let again = true; again;) {                         // the five most alike, each with its true number
    order = Array.from(cand.keys()).sort((a, b) => score[b] - score[a] || a - b).slice(0, 5);
    again = false;
    for (const i of order) if (!whole[i]) { score[i] = Math.min(score[i], share(theirs(i), mine)); whole[i] = 1; again = true; }
  }
  const most = order.map((i) => ({unit: cand[i], alike: round3(score[i]), family: M.ufam[cand[i]]}));
  const tied = [];
  for (let i = 0; i < cand.length; i++) if (score[i] >= M.linked) tied.push(i);
  if (!tied.length) {
    return {how: 'none', unit: cand[best], alike: round3(score[best]), family: 0, nearest_family: M.ufam[cand[best]], links: 0, links_family: 0, others: [], most};
  }
  const tally = new Map();          // family -> [links, the most alike, its unit], in the order the families come
  for (const i of tied) {
    const f = M.ufam[cand[i]], had = tally.get(f) || [0, 0, -1];
    tally.set(f, [had[0] + 1, Math.max(had[1], score[i]), score[i] > had[1] ? cand[i] : had[2]]);
  }
  const real = Array.from(tally.keys()).filter((f) => f > 0), among = real.length ? real : Array.from(tally.keys());
  let f = among[0];
  for (const g of among) { const a = tally.get(g), b = tally.get(f); if (a[0] > b[0] || (a[0] === b[0] && a[1] > b[1])) f = g; }
  const [n, alike, unit] = tally.get(f);
  const others = Array.from(tally.entries()).filter(([g]) => g !== f).map(([g, t]) => [g, t[0]]).sort((a, b) => b[1] - a[1]);
  return {how: 'alike', unit, alike: round3(alike), family: f, links: tied.length, links_family: n, others, most};
}
function placeAll(seqs, skip, say) {       // seqs: units already read as circles with no strand. skip: for each, a unit of the map to leave out, or -1
  const out = new Array(seqs.length), fresh = [];
  seqs.forEach((s, i) => {
    const u = lookup(s);
    if (u >= 0 && u !== skip[i]) out[i] = {how: 'same', unit: u, alike: 1, family: M.ufam[u], links: 0, links_family: 0, others: [], most: []};
    else fresh.push(i);
  });
  for (let a = 0; a < fresh.length; a += BATCH) {
    const some = fresh.slice(a, a + BATCH);
    if (say) say(a, fresh.length);
    const dots = compare(some.map((i) => words(seqs[i])));
    some.forEach((i, q) => { const cand = candidates(dots[q], skip[i]), edge = AT_EDGE; out[i] = Object.assign(verdict(seqs[i], cand), {read: cand.length, edge}); });
  }
  return out;
}

// ---------------------------------------------------------------- the chance level: the unit shuffled, and read backwards
function seeded(text) {            // a small fixed generator, started from the unit itself: the same unit is shuffled the same way every time
  let a = hashOf(encoder.encode(text), 0, text.length) ^ 0x9E3779B9;
  return () => { a = (a + 0x6D2B79F5) >>> 0; let t = a; t = Math.imul(t ^ (t >>> 15), t | 1); t ^= t + Math.imul(t ^ (t >>> 7), t | 61); return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
}
function shuffled(unit, times) {
  if (new Set(unit).size < 2) return [];
  const next = seeded(unit), out = [];
  for (let t = 0; t < times; t++) {
    const bases = Array.from(unit);
    for (let i = bases.length - 1; i > 0; i--) { const j = Math.floor(next() * (i + 1)), x = bases[i]; bases[i] = bases[j]; bases[j] = x; }
    out.push(canonical(bases.join('')));
  }
  return out;
}
function place(units, opts, say) { // units: read as circles already. Returns one record for each, as place.py's
  const skip = opts.skip || units.map(() => -1);
  const placed = placeAll(units, skip, (a, n) => say(n > 1 ? `placing unit ${a + 1} of ${n}` : 'going through the units of the map'));
  const back = units.map((u) => canonical(Array.from(u).reverse().join('')));
  const need = [];
  if (opts.backwards !== false) back.forEach((b, i) => { if (b !== units[i]) need.push(i); });
  const backPlaced = placeAll(need.map((i) => back[i]), need.map(() => -1), (a, n) => say(n > 1 ? `placing the backward readings: ${a + 1} of ${n}` : 'placing it read backwards'));
  const backwards = units.map((u, i) => opts.backwards === false ? null : ['again', 1, placed[i].family]), backEdge = units.map(() => 0);
  need.forEach((i, at) => { backwards[i] = [backPlaced[at].how, backPlaced[at].alike, backPlaced[at].family]; backEdge[i] = backPlaced[at].edge || 0; });
  const tallies = units.map(() => null);
  if (opts.shuffles) {
    const made = [], owner = [];
    units.forEach((u, i) => { tallies[i] = [0, 0, 0, 0, 0]; for (const s of shuffled(u, opts.shuffles)) { made.push(s); owner.push(i); } });
    const got = placeAll(made, made.map(() => -1), (a, n) => say(`placing the shuffles: ${a + 1} of ${n}`));
    made.forEach((s, at) => {
      const i = owner[at], t = tallies[i], r = got[at];
      t[0]++;
      if (s === units[i]) t[1]++; else if (r.how === 'same') t[2]++; else if (r.how === 'alike') t[3]++;
      if (r.how !== 'none' && placed[i].how !== 'none' && r.family === placed[i].family) t[4]++;
    });
  }
  return units.map((u, i) => Object.assign({}, placed[i], {query: u, backwards: backwards[i], back_edge: backEdge[i], shuffles: tallies[i]}));
}

// ---------------------------------------------------------------- a longer sequence: tandem.py finds its arrays, in Python built for the browser
let PY = null;                     // the Python that runs tandem.py, once it is loaded
const GLUE = `
import json, os, re, sys, types
os.environ['TANDEM_PURE'] = '1'            # no C compiler here: the Python of tandem.py runs, and gives the same arrays
STOOD_IN = []
for name in ('ctypes', 'subprocess'):      # tandem.py needs these two only to build and load its compiled core, which is not used here
    try:
        __import__(name)
    except ImportError:
        sys.modules[name] = types.ModuleType(name)
        STOOD_IN.append(name)
sys.path.insert(0, '/work')
import tandem

RECORDS = []

def begin(path):
    """The records of a FASTA file as tandem.py reads them: each one's name and length."""
    offsets = {}
    RECORDS.clear()
    for name, seq in tandem.read_fasta(path, offsets):
        seq = seq.upper()
        if re.search('[^ACGT]', seq):
            seq = re.sub('[^ACGT]', 'N', seq)
        RECORDS.append((name, seq, offsets.get(name, 0)))
    return json.dumps({'columns': tandem.COLUMNS, 'lengths': [[name, len(seq)] for name, seq, _ in RECORDS],
                       'compiled': tandem.core() is not None, 'stood_in': STOOD_IN, 'python': sys.version.split()[0]})

def arrays(i):
    """What tandem.py prints for one record: a row for each array."""
    name, seq, offset = RECORDS[i]
    return json.dumps([[str(v) for v in tandem.row(name, call, offset)] for call in tandem.find_arrays(seq, max_period=tandem.MAX_PERIOD)])
`;
async function python(say) {
  if (PY) return PY;
  say('fetching Python for the browser (Pyodide), once');
  let pyodide;
  try {
    pyodide = await import('./pyodide/pyodide.mjs');
  } catch (e) {
    throw new Error('Python for the browser (Pyodide) could not be fetched from this site: ' + String(e && e.message || e));
  }
  const py = await pyodide.loadPyodide();
  say('fetching tandem.py');
  const answer = await fetch('tandem.py');
  if (!answer.ok) throw new Error('tandem.py could not be fetched from this site');
  py.FS.mkdirTree('/work');
  py.FS.writeFile('/work/tandem.py', await answer.text());
  py.runPython(GLUE);
  PY = py;
  return py;
}
async function arraysOf(fasta, say) {
  const py = await python(say);
  py.FS.writeFile('/work/new.fa', fasta);
  const started = Date.now();
  const head = JSON.parse(py.runPython('begin("/work/new.fa")'));
  const rows = [], total = head.lengths.reduce((a, r) => a + r[1], 0);
  let done = 0;
  for (let i = 0; i < head.lengths.length; i++) {          // record by record, so that the page can say how far it is
    say(`tandem.py is looking for arrays: ${done.toLocaleString('en-US')} of ${total.toLocaleString('en-US')} bases done` + (head.lengths.length > 1 ? `, record ${i + 1} of ${head.lengths.length}` : ''));
    for (const row of JSON.parse(py.runPython(`arrays(${i})`))) rows.push(row);
    done += head.lengths[i][1];
  }
  return Object.assign(head, {rows, seconds: (Date.now() - started) / 1000});
}

// ---------------------------------------------------------------- what the page asks
self.onmessage = async (ev) => {
  const m = ev.data, say = (text) => self.postMessage({type: 'progress', id: m.id, text});
  try {
    if (m.type === 'map') {
      // a unit of the map counts a new unit among its own k nearest if the new one is nearer than its k-th: the line, made as place.py makes it
      const dotk = new Float64Array(m.far.length);
      for (let u = 0; u < dotk.length; u++) dotk[u] = m.norm2 * (1 - m.far[u] * m.far[u]);
      M = {useq: m.useq, uoff: m.uoff, dotk, ufam: m.ufam, n: m.uoff.length - 1, linked: m.linked, k: m.k, reverse: m.reverse};
      columns(); index();
      self.postMessage({type: 'ready', id: m.id});
    } else if (m.type === 'canonical') {
      self.postMessage({type: 'done', id: m.id, units: m.units.map(canonical)});
    } else if (m.type === 'place') {
      const units = m.raw ? m.units : m.units.map(canonical);
      self.postMessage({type: 'done', id: m.id, placed: place(units, {shuffles: m.shuffles || 0, skip: m.skip, backwards: m.backwards}, say)});
    } else if (m.type === 'arrays') {
      self.postMessage({type: 'done', id: m.id, found: await arraysOf(m.fasta, say)});
    } else if (m.type === 'fetched') {     // every address this worker has fetched from, for the check that nothing comes from another site
      self.postMessage({type: 'done', id: m.id, fetched: performance.getEntriesByType('resource').map((r) => r.name)});
    } else if (m.type === 'round') {       // numbers written to three places, for a check of the writing
      self.postMessage({type: 'done', id: m.id, rounded: m.numbers.map(round3)});
    } else if (m.type === 'alike') {       // two units, for a check of the measure
      const a = codes(m.a), b = codes(m.b);
      self.postMessage({type: 'done', id: m.id, share: [share(a, b), share(b, a)]});
    } else {
      throw new Error('the worker was asked for something it does not do: ' + m.type);
    }
  } catch (e) {
    self.postMessage({type: 'failed', id: m.id, message: String(e && e.message || e)});
  }
};
