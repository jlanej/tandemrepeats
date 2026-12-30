// The page that shows several genomes on the map of the tandem repeats of T2T-CHM13.
// It holds one row per array of T2T-CHM13 and, for each other genome, what stands at that array's place there
// and how much longer or shorter it is; and each other genome's arrays that have no partner in T2T-CHM13.
// Every view counts from those rows, so a choice made in one view (a family, squares of the map, a stretch of a
// chromosome) is the same choice in the others. Nothing is fetched from another site.

const $ = (s, root = document) => root.querySelector(s);
const el = (tag, cls, text) => { const e = document.createElement(tag); if (cls) e.className = cls; if (text != null) e.textContent = text; return e; };
const TYPES = { u8: Uint8Array, u16: Uint16Array, u32: Uint32Array, i16: Int16Array, i32: Int32Array, f32: Float32Array };
const fmt = (n) => Math.round(n).toLocaleString('en-US');
const pct = (a, b, digits = 1) => (b ? (100 * a / b).toFixed(digits) + '%' : 'no count');
const bases = (n) => (n >= 1e6 ? (n / 1e6).toFixed(n >= 1e8 ? 0 : n >= 1e7 ? 1 : 2) + ' Mb' : n >= 1e4 ? (n / 1e3).toFixed(0) + ' kb' : fmt(n) + ' bases');

let META, G, N, CX, CY, NCELL, NBIN, NFAM, COL, A, PEOPLE, FLOOR, ORDER, CONTROLS, READ;
const D = {};
const S = { focus: 0, measure: 'amount', fam: -1, cells: null, cellBox: null, bin: null, locus: -1, numbers: false, sort: 'kinds', unclear: false };
const MEASURES = {
  amount: { one: 'its arrays\u2019 lengths added up, beside T2T-CHM13\u2019s', all: 'how far the genomes are apart in bases in arrays' },
  alleles: { one: "share of T2T-CHM13's arrays whose array here has another length", all: "share of T2T-CHM13's arrays whose array has another length, over all genomes" },
  only: { one: 'share of this genome\u2019s arrays whose repeat T2T-CHM13 hardly has', all: 'share of the other genomes\u2019 arrays whose repeat T2T-CHM13 hardly has' },
};

// ---------------------------------------------------------------- data

async function column(name, tries = 3) {
  try {
    const r = await fetch(`genomes/${name}.bin`);
    if (!r.ok) throw new Error(`${name}: ${r.status}`);
    const buf = await new Response(r.body.pipeThrough(new DecompressionStream('gzip'))).arrayBuffer();
    return new TYPES[META.columns[name]](buf);
  } catch (error) {                       // a connection that drops is asked again, twice
    if (tries <= 1) throw error;
    await new Promise((done) => setTimeout(done, 400));
    return column(name, tries - 1);
  }
}

function prepare() {
  FLOOR = META.genomes.findIndex((g) => g.role === 'control' && g.floor === 'yes');
  if (FLOOR < 0) FLOOR = META.genomes.findIndex((g) => g.role === 'control');
  PEOPLE = META.genomes.map((g, i) => i).filter((i) => META.genomes[i].role === 'genome');
  if (!PEOPLE.length) PEOPLE = META.genomes.map((g, i) => i).slice(1);
  // lanes, columns and rows: T2T-CHM13, the people, then the controls (another assembly before the ones made here)
  CONTROLS = META.genomes.map((g, i) => i).filter((i) => i > 0 && !PEOPLE.includes(i)).sort((a, b) => (META.genomes[a].terms === 'made here') - (META.genomes[b].terms === 'made here') || a - b);
  ORDER = [0, ...PEOPLE, ...CONTROLS];
  READ = META.genomes.map((g) => Boolean(g.no_partner && g.no_partner.looked_at));
  N = META.n; G = META.genomes.length; CX = META.cellsX; CY = META.cellsY; NCELL = CX * CY; NBIN = META.nBins; NFAM = META.families.length;
  D.tfam = new Uint16Array(N); D.tcell = new Uint32Array(N); D.tbin = new Uint16Array(N); D.tchr = new Uint8Array(N); D.tauto = new Uint8Array(N);
  D.long = [];                         // arrays that lie over more than one stretch of a chromosome: their bases are shared out
  D.t_start = new Uint32Array(N);      // a start is stored as its distance from the start before it on the same chromosome
  for (const c of META.chroms) { let at = 0; for (let i = c.first; i < c.first + c.count; i++) { at += D.t_step[i]; D.t_start[i] = at; } }
  META.chroms.forEach((c, k) => {
    const autosome = /^chr\d+$/.test(c.name) ? 1 : 0;
    for (let i = c.first; i < c.first + c.count; i++) {
      D.tchr[i] = k; D.tauto[i] = autosome;
      D.tbin[i] = c.binFirst + Math.min(c.bins - 1, Math.floor((D.t_start[i] + (D.t_bp[i] >> 1)) / META.bin));
      if (D.t_bp[i] > META.bin / 4 && Math.floor(D.t_start[i] / META.bin) !== Math.floor((D.t_start[i] + D.t_bp[i] - 1) / META.bin)) D.long.push(i);
    }
  });
  for (let i = 0; i < N; i++) { const u = D.t_unit[i]; D.tfam[i] = D.ufam[u]; D.tcell[i] = D.ucell[u]; }
  D.delta = [null]; D.kind = [null]; D.x = [null]; D.turned = [null];
  // a haplotype has no chrY, or no chrX: T2T-CHM13's arrays there are left out of what that genome is set beside
  D.lack = META.genomes.map((g) => { const m = new Uint8Array(META.chroms.length); for (const name of g.lacks || []) { const k = META.chroms.findIndex((c) => c.name === name); if (k >= 0) m[k] = 1; } return m; });
  D.lacksAny = META.genomes.map((g) => (g.lacks || []).length > 0);
  for (let g = 1; g < G; g++) {
    const d = D['d' + g], far = D['far' + g], delta = new Int32Array(N);
    for (let i = 0; i < N; i++) delta[i] = d[i];
    const h = far.length / 2;
    for (let j = 0; j < h; j++) delta[far[j]] = far[h + j];
    const packed = D['k' + g], kind = new Uint8Array(N), turned = new Uint8Array(N);      // the kind, and one bit: the partner lies in a stretch turned round
    for (let i = 0; i < N; i++) { kind[i] = packed[i] & 7; turned[i] = packed[i] >> 3; }
    D.delta.push(delta); D.kind.push(kind); D.turned.push(turned);
    const u = D[`x${g}u`], chr = D[`x${g}c`], pos = D[`x${g}p`];
    const bin = new Uint16Array(u.length), cell = new Uint32Array(u.length);
    for (let j = 0; j < u.length; j++) {
      cell[j] = D.ucell[u[j]];
      const c = META.chroms[chr[j]];
      bin[j] = c ? c.binFirst + Math.min(c.bins - 1, Math.floor(pos[j] / META.bin)) : 65535;
    }
    const xb = D[`x${g}b`], long = [];
    for (let j = 0; j < u.length; j++) if (xb[j] > META.bin / 4 && bin[j] !== 65535) long.push(j);
    D.x.push({ u, bp: xb, chr, pos, flag: D[`x${g}f`], fam: D[`x${g}m`], bin, cell, n: u.length, long });
  }
  // the units of each square of the map, the ones with most arrays first
  const perUnit = new Uint32Array(META.nUnits);
  for (let i = 0; i < N; i++) perUnit[D.t_unit[i]]++;
  D.unitArrays = perUnit;
  const count = new Uint32Array(NCELL + 1);
  for (let u = 0; u < META.nUnits; u++) count[D.ucell[u] + 1]++;
  for (let c = 0; c < NCELL; c++) count[c + 1] += count[c];
  const at = count.slice(0, NCELL), list = new Uint32Array(META.nUnits);
  for (let u = 0; u < META.nUnits; u++) list[at[D.ucell[u]]++] = u;
  D.cellFirst = count; D.cellUnits = list;
  D.textOf = new TextDecoder();
  // T2T-CHM13's arrays by square of the map and by stretch of chromosome: what the pointer picks in one view, the other lights up
  const by = (keyOf, size) => {
    const first = new Uint32Array(size + 1);
    for (let i = 0; i < N; i++) first[keyOf[i] + 1]++;
    for (let q = 0; q < size; q++) first[q + 1] += first[q];
    const next = first.slice(0, size), rows = new Uint32Array(N);
    for (let i = 0; i < N; i++) rows[next[keyOf[i]]++] = i;
    return { first, rows };
  };
  D.byCell = by(D.tcell, NCELL); D.byBin = by(D.tbin, NBIN);
}

function unitText(u, most = 40) {
  const a = D.uoff[u], b = D.uoff[u + 1];
  if (b > a) { const s = D.textOf.decode(D.useq.subarray(a, b)); return s.length > most ? s.slice(0, most - 1) + '…' : s; }
  return `a unit of ${fmt(D.ulen[u])} bases`;
}

function familyName(f, short = false) {
  if (!f) return 'in no family';
  return (short && META.familyLabels[f]) || META.families[f];
}

// ---------------------------------------------------------------- counting

function blank(n) {
  return { n, sumT: new Float64Array(n), nT: new Uint32Array(n),
    per: Array.from({ length: G }, () => ({ sum: new Float64Array(n), paired: new Uint32Array(n), differ: new Uint32Array(n), nothing: new Uint32Array(n),
      untied: new Uint32Array(n), untiedBp: new Float64Array(n), nothingBp: new Float64Array(n), same: new Uint32Array(n), byUnit: new Uint32Array(n), extras: new Uint32Array(n), xsum: new Float64Array(n),
      gone: new Float64Array(n), lone: new Uint32Array(n), lsum: new Float64Array(n), looked: new Uint32Array(n), hardly: new Uint32Array(n), hsum: new Float64Array(n) })) };
}

function count() {
  // each view leaves out the choice made in itself, so that it still shows what could be chosen there
  const f = S.fam, cm = S.cells, bn = S.bin;
  A = { cell: blank(NCELL), bin: blank(NBIN), fam: blank(NFAM), all: blank(1), everyPaired: 0, everySame: 0, autosomal: 0 };
  const { tfam, tcell, tbin, t_bp, t_period, tauto, tchr } = D;
  const views = [A.cell, A.bin, A.fam, A.all];
  const key = [0, 0, 0, 0], on = [false, false, false, false];
  const isPerson = META.genomes.map((g, i) => PEOPLE.includes(i));
  for (let i = 0; i < N; i++) {
    const fam = tfam[i], c = tcell[i], b = tbin[i], bp = t_bp[i];
    const okF = f < 0 || fam === f, okC = !cm || cm[c] === 1, okB = !bn || (b >= bn[0] && b < bn[1]);
    on[0] = okF && okB; on[1] = okF && okC; on[2] = okC && okB; on[3] = okF && okC && okB;
    if (!(on[0] || on[1] || on[2])) continue;
    key[0] = c; key[1] = b; key[2] = fam;
    for (let v = 0; v < 4; v++) if (on[v]) { views[v].sumT[key[v]] += bp; views[v].nT[key[v]]++; }
    let every = true, same = true;
    for (let g = 1; g < G; g++) {
      const k = D.kind[g][i], person = isPerson[g];
      if (k >= 2) {
        const dl = D.delta[g][i];
        if (dl !== 0 && person) same = false;
        for (let v = 0; v < 4; v++) if (on[v]) {
          const p = views[v].per[g], q = key[v];
          p.sum[q] += bp + dl; p.paired[q]++;
          if (dl !== 0) { p.differ[q]++; if (dl >= t_period[i] || -dl >= t_period[i]) p.byUnit[q]++; }
          if (k === 2) p.same[q]++;
        }
      } else {
        if (person) every = false;
        const gone = D.lack[g][tchr[i]] === 1;
        for (let v = 0; v < 4; v++) if (on[v]) { const p = views[v].per[g]; if (k === 1) { p.nothing[key[v]]++; p.nothingBp[key[v]] += bp; } else { p.untied[key[v]]++; p.untiedBp[key[v]] += bp; if (gone) p.gone[key[v]] += bp; } }
      }
    }
    if (on[3] && tauto[i]) { A.autosomal++; if (every) { A.everyPaired++; if (same) A.everySame++; } }
  }
  for (let g = 1; g < G; g++) {
    const x = D.x[g];
    for (let j = 0; j < x.n; j++) {
      const fam = x.fam[j], c = x.cell[j], b = x.bin[j], bp = x.bp[j];
      const okF = f < 0 || fam === f, okC = !cm || cm[c] === 1, okB = !bn || (b >= bn[0] && b < bn[1]);
      on[0] = okF && okB; on[1] = okF && okC && b !== 65535; on[2] = okC && okB; on[3] = okF && okC && okB;
      key[0] = c; key[1] = b; key[2] = fam;
      // between two ties, and T2T-CHM13 has no array at its place; and what T2T-CHM13's sequence holds there (0: not looked at, 3: hardly the repeat)
      const lone = (x.flag[j] & 4) !== 0, read = (x.flag[j] >> 3) & 3;
      for (let v = 0; v < 4; v++) if (on[v]) {
        const p = views[v].per[g], q = key[v];
        p.extras[q]++; p.xsum[q] += bp;
        if (lone) { p.lone[q]++; p.lsum[q] += bp; if (read) { p.looked[q]++; if (read === 3) { p.hardly[q]++; p.hsum[q] += bp; } } }
      }
    }
  }
  spread(f, cm);
  values();
}

// A satellite of megabases lies over many stretches of its chromosome. Its bases, and those of its partner in each genome, are
// shared out over the stretches it lies over in T2T-CHM13; it is still counted once, in the stretch of its middle.
function spread(f, cm) {
  const share = (i, from, to, each) => {
    const c = META.chroms[D.tchr[i]], first = Math.floor(from / META.bin), last = Math.min(c.bins - 1, Math.floor(to / META.bin));
    for (let b = Math.max(0, first); b <= last; b++) {
      const over = Math.min(to + 1, (b + 1) * META.bin) - Math.max(from, b * META.bin);
      if (over > 0) each(c.binFirst + b, over / (to - from + 1));
    }
  };
  for (const i of D.long) {
    if ((f >= 0 && D.tfam[i] !== f) || (cm && cm[D.tcell[i]] !== 1)) continue;
    const bp = D.t_bp[i], mid = D.tbin[i], from = D.t_start[i], to = from + bp - 1;
    A.bin.sumT[mid] -= bp;
    share(i, from, to, (b, part) => { A.bin.sumT[b] += bp * part; });
    for (let g = 1; g < G; g++) {
      const k = D.kind[g][i], p = A.bin.per[g];
      if (k === 0) { p.untiedBp[mid] -= bp; share(i, from, to, (b, part) => { p.untiedBp[b] += bp * part; }); }
      if (k === 0 && D.lack[g][D.tchr[i]] === 1) { p.gone[mid] -= bp; share(i, from, to, (b, part) => { p.gone[b] += bp * part; }); }
      if (k === 1) { p.nothingBp[mid] -= bp; share(i, from, to, (b, part) => { p.nothingBp[b] += bp * part; }); }
      if (k < 2) continue;
      const len = bp + D.delta[g][i];
      p.sum[mid] -= len;
      share(i, from, to, (b, part) => { p.sum[b] += len * part; });
    }
  }
  for (let g = 1; g < G; g++) {
    const x = D.x[g];
    for (const j of x.long) {
      if ((f >= 0 && x.fam[j] !== f) || (cm && cm[x.cell[j]] !== 1)) continue;
      const c = META.chroms[x.chr[j]], bp = x.bp[j], from = Math.max(1, x.pos[j] - (bp >> 1)), to = Math.min(c.size, from + bp - 1);
      A.bin.per[g].xsum[x.bin[j]] -= bp;
      const first = Math.floor(from / META.bin), last = Math.min(c.bins - 1, Math.floor(to / META.bin));
      for (let b = first; b <= last; b++) {
        const over = Math.min(to + 1, (b + 1) * META.bin) - Math.max(from, b * META.bin);
        if (over > 0) A.bin.per[g].xsum[c.binFirst + b] += bp * over / (to - from + 1);
      }
    }
  }
}

// What the colour says for one genome (or for all, g = 0) at one key of one view: [value, weight], value NaN where there is nothing.
function reading(view, g, q) {
  const m = S.measure, v = view.v;
  if (g > 0) {
    const p = view.per[g], w = v.per[g];
    if (m === 'amount') {
      const here = Math.max(view.sumT[q] - p.gone[q], p.sum[q] + p.xsum[q]);
      // a stretch where nothing ties this genome to T2T and none of its arrays could be put is not compared; nor, for a genome
      // much of which could be put nowhere, a stretch where T2T's arrays found no partner
      if (view === A.bin && p.xsum[q] === 0 && p.untiedBp[q] + (META.genomes[g].loose ? p.nothingBp[q] : 0) > 0.5 * view.sumT[q]) return [NaN, 0];
      return here > 0 ? [Math.log2((w.s[q] + 1) / (w.t[q] + 1)), here] : [NaN, 0];
    }
    if (m === 'alleles') return p.paired[q] ? [w.differ[q] / w.paired[q], p.paired[q]] : [NaN, 0];
    if (!READ[g]) return [NaN, 0];                          // this genome's arrays with no partner were not read in T2T-CHM13's sequence
    const all = p.looked[q] + p.paired[q];
    return all ? [w.hardly[q] / (w.looked[q] + w.paired[q]), all] : [NaN, 0];
  }
  if (m === 'amount') {
    let lo = 0, hi = 0, here = 0;
    for (const h of PEOPLE) {
      const p = view.per[h], base = view.sumT[q] - p.gone[q], own = p.sum[q] + p.xsum[q];
      if (!(base > 0 || own > 0)) continue;                 // a chromosome this haplotype has none of
      if (view === A.bin && p.xsum[q] === 0 && p.untiedBp[q] + (META.genomes[h].loose ? p.nothingBp[q] : 0) > 0.5 * view.sumT[q]) continue;
      const r = Math.max(-3, Math.min(3, Math.log2((v.per[h].s[q] + 1) / (v.per[h].t[q] + 1))));
      if (r < lo) lo = r; if (r > hi) hi = r;
      here = Math.max(here, base, own);
    }
    return here > 0 ? [hi - lo, here] : [NaN, 0];
  }
  let a = 0, b = 0, here = 0;
  for (const h of PEOPLE) {
    const p = view.per[h], w = v.per[h];
    if (m === 'alleles') { a += w.differ[q]; b += w.paired[q]; here += p.paired[q]; } else if (READ[h]) { a += w.hardly[q]; b += w.looked[q] + w.paired[q]; here += p.looked[q] + p.paired[q]; }
  }
  return here && b ? [a / b, here] : [NaN, 0];
}

// On the map one long array can decide a square. So a square's colour goes by the square and those within
// a few squares of it (META.shown.smooth), counted together; how strongly it is drawn, and what the pointer reads, go by the square alone.
function blurred(src) {
  const tmp = new Float64Array(NCELL), out = new Float64Array(NCELL), SMOOTH = META.shown.smooth;
  for (let y = 0; y < CY; y++) {
    const row = y * CX;
    let run = 0;
    for (let x = 0; x < Math.min(SMOOTH, CX); x++) run += src[row + x];
    for (let x = 0; x < CX; x++) {
      if (x + SMOOTH < CX) run += src[row + x + SMOOTH];
      if (x - SMOOTH - 1 >= 0) run -= src[row + x - SMOOTH - 1];
      tmp[row + x] = run;
    }
  }
  for (let x = 0; x < CX; x++) {
    let run = 0;
    for (let y = 0; y < Math.min(SMOOTH, CY); y++) run += tmp[y * CX + x];
    for (let y = 0; y < CY; y++) {
      if (y + SMOOTH < CY) run += tmp[(y + SMOOTH) * CX + x];
      if (y - SMOOTH - 1 >= 0) run -= tmp[(y - SMOOTH - 1) * CX + x];
      out[y * CX + x] = run;
    }
  }
  return out;
}
function values() {                  // what each view's colour is worked out from
  // t: what a genome is set beside, T2T-CHM13's bases in arrays without the chromosomes that genome has none of
  const plain = (view) => ({ t: view.sumT, per: view.per.map((p, g) => ({ s: p.sum.map((x, i) => x + p.xsum[i]), t: D.lacksAny[g] ? view.sumT.map((x, i) => x - p.gone[i]) : view.sumT,
    paired: p.paired, differ: p.differ, extras: p.extras, lone: p.lone, looked: p.looked, hardly: p.hardly })) });
  A.bin.v = plain(A.bin); A.fam.v = plain(A.fam); A.all.v = plain(A.all);
  const whole = blurred(A.cell.sumT);
  A.cell.v = { t: whole, per: A.cell.per.map((p, g) => (g === 0 ? { s: [], t: whole, paired: [], differ: [], extras: [], lone: [], looked: [], hardly: [] }
    : { s: blurred(p.sum.map((x, i) => x + p.xsum[i])), t: D.lacksAny[g] ? blurred(A.cell.sumT.map((x, i) => x - p.gone[i])) : whole,
      paired: blurred(p.paired), differ: blurred(p.differ), extras: blurred(p.extras), lone: blurred(p.lone), looked: blurred(p.looked), hardly: blurred(p.hardly) })) };
}

// ---------------------------------------------------------------- colour

const css = (name) => getComputedStyle(document.body).getPropertyValue(name).trim();
const rgb = (hex) => { const h = hex.replace('#', ''); return [parseInt(h.slice(0, 2), 16), parseInt(h.slice(2, 4), 16), parseInt(h.slice(4, 6), 16)]; };
function ramp(stops) {
  const c = stops.map(rgb), last = c.length - 1;
  return (t) => {
    const x = Math.max(0, Math.min(1, t)) * last, i = Math.min(last - 1, Math.floor(x)), f = x - i;
    return [c[i][0] + f * (c[i + 1][0] - c[i][0]), c[i][1] + f * (c[i + 1][1] - c[i][1]), c[i][2] + f * (c[i + 1][2] - c[i][2])];
  };
}
function theme() {
  COL = {
    less: ramp([css('--mid'), css('--less-1'), css('--less-2'), css('--less-3'), css('--less-4')]),
    more: ramp([css('--mid'), css('--more-1'), css('--more-2'), css('--more-3'), css('--more-4')]),
    seq: ramp([css('--seq-0'), css('--seq-1'), css('--seq-2'), css('--seq-3'), css('--seq-4')]),
    stage: ramp([css('--track'), css('--mute'), css('--ink2')]),        // T2T-CHM13 itself: how much there is, in no hue
    same: rgb(css('--same')), ink: css('--ink'), ink2: css('--ink2'), grid: css('--grid'), axis: css('--axis'), surface: css('--surface'), mute: css('--mute'),
    track: css('--track'),
  };
}
// The scale in use: two-sided for one genome's bases beside T2T's, one-sided for the rest.
function scale(view = 'cell') {
  const m = S.measure, one = S.focus > 0, floor = META.shown.amountFloor[view];
  if (m === 'amount' && one) return { two: true, top: 1, floor, ends: ['half as much', 'the same', 'twice as much'] };
  if (m === 'amount') return { two: false, top: 1, floor, ends: ['all alike', 'one has twice another\u2019s'] };
  if (m === 'alleles') return { two: false, top: 1, floor: META.shown.allelesFloor, ends: ['none differ', 'all differ'] };
  return { two: false, top: 0.05, floor: 0, ends: ['none', 'one in twenty or more'] };
}
function colour(v, sc) {
  if (sc.two) {
    if (Math.abs(v) <= sc.floor) return COL.same;
    return v < 0 ? COL.less(-v / sc.top) : COL.more(v / sc.top);
  }
  if (v <= sc.floor) return COL.same;
  return COL.seq(v / sc.top);
}
const paint = (c, a = 1) => `rgba(${c[0] | 0},${c[1] | 0},${c[2] | 0},${a})`;
function strength(w) {            // how much there is decides how strongly a square is drawn
  return S.measure === 'amount' ? Math.max(0.16, Math.min(1, 0.16 + 0.84 * (Math.log10(w + 1) - 2) / 3.5)) : Math.max(0.22, Math.min(1, 0.22 + 0.78 * Math.log10(w + 1) / 2));
}

// ---------------------------------------------------------------- drawing

function fit(cv, ratio) {
  const dpr = window.devicePixelRatio || 1, w = cv.clientWidth, h = ratio ? Math.round(w / ratio) : cv.clientHeight;
  if (ratio) cv.style.height = h + 'px';
  if (cv.width !== Math.round(w * dpr) || cv.height !== Math.round(h * dpr)) { cv.width = Math.round(w * dpr); cv.height = Math.round(h * dpr); }
  const ctx = cv.getContext('2d');
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  return { w, h, ctx };
}

const pictures = new Map();
const HOT = 0.7;                   // a square that differs is drawn at least this strongly, however little it holds
// The map as a picture, a square of the map to a dot. stage: T2T-CHM13 itself, how much it has, in grey.
// Each picture comes twice: whole, and at half the size for the small maps of the genomes, where of every four squares
// the one that differs most is kept, so that a difference is not thinned out when the map is drawn small.
function picture(g, stage = false) {
  const key = `${g}|${S.measure}|${S.focus > 0}|${stage}`;
  if (pictures.has(key)) return pictures.get(key);
  const img = new ImageData(CX, CY), px = img.data, sc = stage ? null : scaleFor(g), rank = new Float32Array(NCELL);
  for (let q = 0; q < NCELL; q++) {
    let c, w, a;
    if (stage) {
      w = A.cell.sumT[q];
      if (!(w > 0)) continue;
      const t = Math.min(1, Math.log10(w + 1) / 6.5);
      c = COL.stage(t); a = 0.35 + 0.65 * t; rank[q] = a;
    } else {
      const r = reading(A.cell, g, q);
      if (Number.isNaN(r[0])) continue;
      c = colour(r[0], sc); w = r[1];
      // drawn strongly: a square that differs; on a one-sided scale only one that differs by a twentieth of the scale or more
      const hot = c !== COL.same && (sc.two || r[0] >= 0.05 * sc.top);
      a = hot ? Math.max(HOT, strength(w)) : strength(w);
      rank[q] = (hot ? 2 + Math.min(1, Math.abs(r[0]) / sc.top) : 0) + a;
    }
    const at = 4 * q;
    px[at] = c[0]; px[at + 1] = c[1]; px[at + 2] = c[2]; px[at + 3] = 255 * a;
  }
  const full = document.createElement('canvas');
  full.width = CX; full.height = CY;
  full.getContext('2d').putImageData(img, 0, 0);
  const hx = CX >> 1, hy = CY >> 1, half = new ImageData(hx, hy), hp = half.data;
  for (let y = 0; y < hy; y++) for (let x = 0; x < hx; x++) {
    let best = -1, top = 0;
    for (let dy = 0; dy < 2; dy++) for (let dx = 0; dx < 2; dx++) { const q = (2 * y + dy) * CX + 2 * x + dx; if (rank[q] > top) { top = rank[q]; best = q; } }
    if (best < 0) continue;
    const at = 4 * (y * hx + x);
    hp[at] = px[4 * best]; hp[at + 1] = px[4 * best + 1]; hp[at + 2] = px[4 * best + 2]; hp[at + 3] = px[4 * best + 3];
  }
  const small = document.createElement('canvas');
  small.width = hx; small.height = hy;
  small.getContext('2d').putImageData(half, 0, 0);
  const both = { full, small };
  pictures.set(key, both);
  return both;
}
function scaleFor(g, view = 'cell') {             // a small picture of one genome always uses that genome's own scale
  const keep = S.focus;
  S.focus = g; const sc = scale(view); S.focus = keep;
  return sc;
}

function drawMap() {
  const cv = $('#c-map'), { w, h, ctx } = fit(cv, CX / CY);
  ctx.clearRect(0, 0, w, h);
  ctx.imageSmoothingEnabled = false;
  const pic = pictureMain();
  ctx.drawImage(pic, 0, 0, w, h);
  if (S.cellBox) {
    const [x0, y0, x1, y1] = S.cellBox, s = w / CX;
    ctx.strokeStyle = COL.ink; ctx.lineWidth = 1.5;
    ctx.strokeRect(x0 * s - 1, y0 * s - 1, (x1 - x0 + 1) * s + 2, (y1 - y0 + 1) * s + 2);
  }
  if (drag.on && drag.view === 'map') {
    ctx.strokeStyle = COL.ink; ctx.lineWidth = 1; ctx.setLineDash([4, 3]);
    ctx.strokeRect(Math.min(drag.x0, drag.x1), Math.min(drag.y0, drag.y1), Math.abs(drag.x1 - drag.x0), Math.abs(drag.y1 - drag.y0));
    ctx.setLineDash([]);
  }
  // the names of the largest families, where their units lie. A name can be pointed at and clicked like a row of the list of families.
  ctx.font = '11.5px system-ui, -apple-system, "Segoe UI", sans-serif'; ctx.textBaseline = 'middle'; ctx.lineJoin = 'round';
  const placed = [];
  NAMES = [];
  for (const lab of META.labels) {
    const x = lab.x * w, y = (lab.y * CX - META.cellY0) / CY * h, tw = ctx.measureText(lab.name).width;
    const box = [x - 3, y - 7, x + 10 + tw, y + 7];
    if (box[2] > w - 2 || box[1] < 2 || box[3] > h - 2 || placed.some((p) => box[0] < p[2] && box[2] > p[0] && box[1] < p[3] && box[3] > p[1])) continue;
    if (!(A.fam.nT[lab.id] > 0)) continue;
    placed.push(box);
    ctx.fillStyle = COL.ink; ctx.beginPath(); ctx.arc(x, y, 1.6, 0, 6.3); ctx.fill();
    ctx.strokeStyle = COL.surface; ctx.lineWidth = 3; ctx.strokeText(lab.name, x + 7, y);
    ctx.fillStyle = S.fam === lab.id ? COL.ink : COL.ink2; ctx.fillText(lab.name, x + 7, y);
    NAMES.push({ box, fam: lab.id });
  }
  if (LIT && LIT.cells) {                                   // the pointer is on another view: the map goes pale under the squares it picks
    const s = w / CX;
    ctx.fillStyle = COL.surface; ctx.globalAlpha = 0.72; ctx.fillRect(0, 0, w, h); ctx.globalAlpha = 1;
    ctx.fillStyle = COL.ink;
    for (const q of LIT.cellList) ctx.fillRect((q % CX) * s - 0.6, Math.floor(q / CX) * s - 0.6, s + 1.2, s + 1.2);
  }
  if (LIT && LIT.lens) {                                    // the squares the pointer picks on the map itself
    const [x0, y0, x1, y1] = LIT.lens, s = w / CX;
    ctx.strokeStyle = COL.ink; ctx.lineWidth = 1; ctx.setLineDash([3, 2]);
    ctx.strokeRect(x0 * s - 0.5, y0 * s - 0.5, (x1 - x0 + 1) * s + 1, (y1 - y0 + 1) * s + 1);
    ctx.setLineDash([]);
  }
}
let NAMES = [];

// ---------------------------------------------------------------- pointing: what one view picks, the others light up
let LIT = null, litWait = 0;
const chosenRow = (i) => (S.fam < 0 || D.tfam[i] === S.fam) && (!S.cells || S.cells[D.tcell[i]] === 1) && (!S.bin || (D.tbin[i] >= S.bin[0] && D.tbin[i] < S.bin[1]));
function light(from, rows, extra) {
  const cells = new Uint8Array(NCELL), bins = new Uint8Array(NBIN), cellList = [], binList = [];
  let n = 0;
  const units = new Set();
  for (const i of rows) {
    if (!chosenRow(i)) continue;
    n++;
    if (units.size < 100000) units.add(D.t_unit[i]);
    const c = D.tcell[i], b = D.tbin[i];
    if (!cells[c]) { cells[c] = 1; cellList.push(c); }
    if (!bins[b]) { bins[b] = 1; binList.push(b); }
  }
  LIT = n ? { from, n, units: units.size, cells: from === 'map' ? null : cells, cellList, bins: from === 'chr' ? null : bins, binList, ...extra } : null;
  cancelAnimationFrame(litWait);
  litWait = requestAnimationFrame(() => { drawMap(); overlayChr(); sayLit(); });
}
function unlight() {
  if (!LIT) return;
  LIT = null;
  cancelAnimationFrame(litWait);
  litWait = requestAnimationFrame(() => { drawMap(); overlayChr(); sayLit(); });
}
function* rowsOf(index, keys) { for (const q of keys) for (let j = index.first[q]; j < index.first[q + 1]; j++) yield index.rows[j]; }
function* rowsOfFamily(f) { for (let i = 0; i < N; i++) if (D.tfam[i] === f) yield i; }
function sayLit() {
  const m = $('#map-lit'), c = $('#chr-lit'), s = (n, word) => `${fmt(n)} ${word}${n === 1 ? '' : 's'}`;
  m.textContent = ''; c.textContent = '';
  if (!LIT) return;
  const where = s(new Set(LIT.binList.map((b) => META.chroms.findIndex((e) => b >= e.binFirst && b < e.binFirst + e.bins))).size, 'chromosome');
  if (LIT.from === 'map') c.textContent = `The squares under the pointer hold ${s(LIT.units, 'unit')} of T2T-CHM13: their ${s(LIT.n, 'array')}, on ${where}, are marked here.`;
  else if (LIT.from === 'chr') m.textContent = `${LIT.name} holds ${s(LIT.n, 'array')} of ${s(LIT.units, 'unit')}: the squares of those units are marked here.`;
  else { m.textContent = `${LIT.name}: the squares of its units are marked here.`; c.textContent = `${LIT.name}: its ${s(LIT.n, 'array')} in T2T-CHM13, on ${where}, are marked here.`; }
}
function overlayChr() {
  const cv = $('#c-chr');
  if (!CHR.copy) return;
  const ctx = cv.getContext('2d'), dpr = window.devicePixelRatio || 1;
  ctx.setTransform(1, 0, 0, 1, 0, 0);
  ctx.clearRect(0, 0, cv.width, cv.height);
  ctx.drawImage(CHR.copy, 0, 0);
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  if (!LIT || !LIT.bins) return;
  const rowH = G * (CHR.lane + CHR.gap);
  for (const row of CHR.rows) {
    for (let b = 0; b < row.c.bins; b++) {
      if (!LIT.bins[row.c.binFirst + b]) continue;
      const x = row.x0 + b * CHR.perBin, wide = Math.max(1.5, CHR.perBin);
      ctx.fillStyle = COL.ink; ctx.globalAlpha = 0.16; ctx.fillRect(x, row.y0 - 1, wide, rowH + 1); ctx.globalAlpha = 1;
      ctx.fillRect(x, row.y0 - 5, wide, 3.5);
    }
  }
}
function pictureMain() { return picture(S.focus).full; }

function drawGenomes() {
  for (let g = 0; g < G; g++) {
    const cv = $(`#g-${g} canvas`);
    const { w, h, ctx } = fit(cv, CX / CY);
    ctx.clearRect(0, 0, w, h);
    ctx.imageSmoothingEnabled = true; ctx.imageSmoothingQuality = 'high';
    ctx.drawImage(picture(g, g === 0).small, 0, 0, w, h);
    const card = $(`#g-${g}`), facts = $('.facts', card), a = A.all;
    card.setAttribute('aria-pressed', String(S.focus === g));
    facts.textContent = '';
    // with nothing chosen, a genome's total is its bases in arrays, each base once (arrays overlap), as the page of T2T-CHM13 gives it;
    // among chosen arrays only their lengths can be added up, and the card says so
    const chosen = S.fam >= 0 || S.cells || S.bin, whole = bases(META.genomes[g].bases_each_once);
    if (g === 0) {
      facts.append(el('b', null, chosen ? bases(a.sumT[0]) : whole), chosen ? ` added up, ${fmt(a.nT[0])} arrays chosen` : ` in ${fmt(a.nT[0])} arrays`);
      facts.title = chosen ? 'The lengths of the chosen arrays of T2T-CHM13, added up' : 'Bases that lie in one array or more';
    } else {
      const p = a.per[g];
      const lacks = META.genomes[g].lacks || [];
      facts.append(el('b', null, chosen ? bases(p.sum[0] + p.xsum[0]) : whole), ` ${chosen ? 'added up ' : ''}\u00b7 ${pct(p.differ[0], p.paired[0], 0)} differ${lacks.length ? ' \u00b7 no ' + lacks.join(', no ') : ''}`);
      facts.title = chosen ? 'The lengths of this genome\u2019s arrays among those chosen, added up; and the share of its pairs with T2T-CHM13 that differ in length'
        : 'Bases that lie in one array or more; and the share of its pairs with T2T-CHM13 that differ in length';
    }
  }
}

const CHR = { rows: [], lane: 4, gap: 1, left: 30, copy: null };
function drawChr() {
  const cv = $('#c-chr');
  const shown = META.chroms.map((c, k) => ({ c, k })).filter((e) => e.c.size >= 5e6);
  CHR.lane = G > 8 ? 3 : G > 5 ? 4 : 5; CHR.gap = G > 8 ? 0.5 : 1;      // with many genomes the lanes are thin, so that all chromosomes stay on one screen
  const perCol = Math.ceil(shown.length / 2), rowH = G * (CHR.lane + CHR.gap) + 9;
  cv.style.height = perCol * rowH + 6 + 'px';
  const { w, h, ctx } = fit(cv, 0);
  ctx.clearRect(0, 0, w, h);
  const colW = (w - 16) / 2, most = Math.max(...shown.map((e) => e.c.bins)), perBin = (colW - CHR.left - 6) / most;
  const sc = scale('bin');
  CHR.rows = []; CHR.perBin = perBin;
  ctx.font = '12px system-ui, -apple-system, "Segoe UI", sans-serif'; ctx.textBaseline = 'middle';
  shown.forEach((e, i) => {
    const col = i < perCol ? 0 : 1, x0 = col * (colW + 16) + CHR.left, y0 = (i % perCol) * rowH + 6;
    CHR.rows.push({ x0, y0, c: e.c, k: e.k });
    ctx.fillStyle = COL.ink2; ctx.textAlign = 'right'; ctx.fillText(e.c.name.replace('chr', ''), x0 - 8, y0 + G * (CHR.lane + CHR.gap) / 2 - 1); ctx.textAlign = 'left';
    for (let lane = 0; lane < G; lane++) {
      const g = ORDER[lane], y = y0 + lane * (CHR.lane + CHR.gap);
      ctx.fillStyle = COL.track; ctx.fillRect(x0, y, e.c.bins * perBin, CHR.lane);
      for (let b = 0; b < e.c.bins; b++) {
        const q = e.c.binFirst + b;
        let c, a = 1;
        if (g === 0) {
          const t = A.bin.sumT[q];
          if (!(t > 0)) continue;
          c = COL.stage(Math.min(1, Math.log10(t + 1) / 6.5));
        } else {
          const r = reading(A.bin, g, q);
          if (Number.isNaN(r[0])) continue;
          c = colour(r[0], S.focus === 0 ? scaleFor(g, 'bin') : sc); a = Math.max(c === COL.same ? 0.35 : HOT, strength(r[1]));
        }
        ctx.fillStyle = paint(c, a);
        ctx.fillRect(x0 + b * perBin, y, Math.max(1, perBin + 0.3), CHR.lane);
      }
    }
    for (let lane = 1; lane < G; lane++) {               // a stretch that runs the other way in a genome: a dark line along the foot of its lane
      const t = META.genomes[ORDER[lane]].turned;
      if (!t || !PEOPLE.includes(ORDER[lane])) continue;      // not for a control: half the pieces of the turned one are turned by design
      ctx.fillStyle = COL.ink;
      for (const [name, from, to] of t.stretches) {
        if (name !== e.c.name) continue;
        const a = Math.floor(from / META.bin), b = Math.floor(to / META.bin) + 1;
        ctx.fillRect(x0 + a * perBin, y0 + lane * (CHR.lane + CHR.gap) + CHR.lane - 1, Math.max(2, (b - a) * perBin), 1);
      }
    }
    if (S.focus > 0) {                                   // the lane of the genome in view, marked at its left end
      ctx.fillStyle = COL.ink; ctx.fillRect(x0 - 5, y0 + ORDER.indexOf(S.focus) * (CHR.lane + CHR.gap), 3, CHR.lane);
    }
    if (S.bin && S.bin[0] >= e.c.binFirst && S.bin[0] < e.c.binFirst + e.c.bins) {
      ctx.strokeStyle = COL.ink; ctx.lineWidth = 1.5;
      ctx.strokeRect(x0 + (S.bin[0] - e.c.binFirst) * perBin - 1, y0 - 2, (S.bin[1] - S.bin[0]) * perBin + 2, G * (CHR.lane + CHR.gap) + 3);
    }
  });
  if (!CHR.copy) CHR.copy = document.createElement('canvas');
  CHR.copy.width = cv.width; CHR.copy.height = cv.height;
  CHR.copy.getContext('2d').drawImage(cv, 0, 0);
  overlayChr();
  $('#chr-sub').textContent = `Lanes, top to bottom: ${ORDER.map((g) => META.genomes[g].label).join(', ')}. The first lane is T2T-CHM13 itself: the stronger the grey, the more bases in arrays. `
    + `The other lanes show ${S.focus === 0 && S.measure === 'amount' ? 'the lengths of each genome\u2019s arrays, added up, beside T2T-CHM13\u2019s' : MEASURES[S.measure].one}. One mark is ${fmt(META.bin / 1e6)} Mb.`;
}

function drawScale() {
  const box = $('#scale'), sc = scale();
  box.textContent = '';
  const cv = el('canvas');
  cv.width = 340; cv.height = 20;
  const ctx = cv.getContext('2d');
  for (let x = 0; x < 340; x++) {
    const t = x / 339, v = sc.two ? (2 * t - 1) * sc.top : t * sc.top;
    ctx.fillStyle = paint(colour(v, sc)); ctx.fillRect(x, 0, 1, 20);
  }
  if (S.measure === 'alleles') {          // where the controls stand on this scale: what is not biology
    ctx.fillStyle = COL.ink;
    for (const c of META.shown.controls || []) ctx.fillRect(Math.round(c.differ / sc.top * 339), 0, 2, 20);
  }
  box.append(el('span', null, sc.ends[0]), cv, el('span', null, sc.two ? sc.ends[2] : sc.ends[1]));
  if (S.measure === 'alleles' && (META.shown.controls || []).length) {
    box.append(el('span', 'floor', `black marks: ${META.shown.controls.map((c) => `${c.label} ${(100 * c.differ).toFixed(c.differ < 0.1 ? 1 : 0)}%`).join(', ')}`));
  }
  const note = el('span', 'floor');
  note.append(el('i'), ' ');
  const sw = el('span', 'key'); const dot = el('i'); dot.style.background = paint(COL.same); sw.append(dot, META.shown.floorNote[S.measure] || 'the same');
  box.append(sw);
}

// ---------------------------------------------------------------- the genomes, side by side

// Where each small map stands: T2T-CHM13 with the control that sets the grey under it; then a column for each person, the
// maternal haplotype above the paternal one; then the other controls. A genome of the table that is not on the page keeps
// its place, so that a person's two haplotypes never part.
function places() {
  const at = new Map(), columns = [];
  const column = (key) => { let c = columns.indexOf(key); if (c < 0) { columns.push(key); c = columns.length - 1; } return c + 1; };
  const all = [...META.genomes.map((g, i) => ({ g, i })), ...(META.notThere || []).map((g) => ({ g, i: -1 }))].sort((a, b) => a.g.row - b.g.row);
  const used = new Set(), put = (e, c, r) => { used.add(`${c},${r}`); at.set(e, [c, r]); };
  for (const e of all) if (e.g.role === 'stage') put(e, column('stage'), 1);
  for (const e of all) if (e.g.role === 'control' && e.g.floor === 'yes' && !used.has('1,2')) put(e, 1, 2);
  for (const e of all) {
    if (e.g.role !== 'genome') continue;
    const c = column('person ' + e.g.person), want = /^pat/.test(e.g.haplotype) ? 2 : 1;
    put(e, c, used.has(`${c},${want}`) ? 3 - want : want);
  }
  let c = columns.length + 1, r = 1;
  for (const e of all) { if (at.has(e)) continue; put(e, c, r); if (r === 2) { c++; r = 1; } else r = 2; }
  return at;
}

function buildGenomes() {
  const row = $('#genomes'), at = places();
  for (const [e, [c, r]] of at) {
    if (e.i >= 0) continue;
    const gap = el('div', 'card genome absent');           // a genome that is not on the page yet: its place is kept and says so
    gap.style.setProperty('--col', c); gap.style.setProperty('--row', r);
    gap.append(el('div', 'who', e.g.label), el('div', 'dim', 'not on the page: its arrays could not be read to the end'));
    row.append(gap);
  }
  META.genomes.forEach((g, i) => {
    const card = el('button', 'card genome');
    card.id = `g-${i}`;
    for (const [e, [c, r]] of at) if (e.i === i) { card.style.setProperty('--col', c); card.style.setProperty('--row', r); }
    const who = el('div', 'who', g.label);
    who.append(el('span', null, ` \u00b7 ${g.role === 'control' ? 'control: ' : ''}${g.population}`));
    card.append(who, el('canvas'), el('div', 'facts'));
    who.title = `${g.label}: ${g.population}. ${g.assembly}.`;
    card.title = i === 0 ? 'T2T-CHM13 itself. Click to see all genomes together.' : `Click to see ${g.label} beside T2T-CHM13 in every view.`;
    card.addEventListener('click', () => { S.focus = i === S.focus ? 0 : i; refresh(false); });
    row.append(card);
  });
}

// ---------------------------------------------------------------- families, genome by genome

function drawFamilies() {
  const table = $('#fam-table'), v = A.fam, sc = scale('fam');
  const rows = [];
  for (let f = 0; f < NFAM; f++) if (v.nT[f] > 0) rows.push(f);
  rows.sort((a, b) => v.sumT[b] - v.sumT[a]);
  const shown = rows.slice(0, 70);
  if (S.fam >= 0 && !shown.includes(S.fam)) shown.push(S.fam);
  table.textContent = '';
  const head = el('tr');
  const once = !(S.cells || S.bin) && META.familyBases;            // each base once, where the whole family is in view
  const mbHead = el('th', 'n', once ? 'T2T, Mb' : 'T2T, Mb added up');
  mbHead.title = once ? 'Bases of T2T-CHM13 that lie in an array of this family, each base once' : 'The lengths of the chosen arrays of this family in T2T-CHM13, added up';
  head.append(el('th', null, 'family'), mbHead, el('th', 'n', 'arrays'));
  for (const g of ORDER.slice(1)) head.append(el('th', 'g' + (CONTROLS[0] === g ? ' first-control' : ''), META.genomes[g].label));
  table.append(head);
  for (const f of shown) {
    const tr = el('tr', 'pick' + (f === S.fam ? ' on' : ''));
    tr.dataset.fam = f;
    const name = el('td', 'name', familyName(f, true));
    name.title = familyName(f);
    const mbT = once ? META.familyBases[f] : v.sumT[f];
    tr.append(name, el('td', 'n', (mbT / 1e6).toFixed(mbT >= 1e7 ? 1 : 2)), el('td', 'n', fmt(v.nT[f])));
    for (const g of ORDER.slice(1)) {
      const td = el('td', 'c' + (CONTROLS[0] === g ? ' first-control' : '')), r = reading(v, g, f);
      if (S.numbers) {
        td.className = 'n' + (CONTROLS[0] === g ? ' first-control' : ''); td.textContent = Number.isNaN(r[0]) ? '' : S.measure === 'amount' ? (r[0] >= 0 ? '+' : '') + (100 * (2 ** r[0] - 1)).toFixed(0) + '%' : (100 * r[0]).toFixed(0) + '%';
      } else {
        // a mark is the fainter the less it rests on: a family of chrY has a handful of arrays elsewhere, and they must not shout
        const dot = el('i'), shade = Number.isNaN(r[0]) ? null : colour(r[0], S.focus === 0 ? scaleFor(g, 'fam') : sc);
        dot.style.background = shade ? paint(shade, shade === COL.same ? 1 : Math.max(0.3, strength(r[1]))) : 'transparent';
        td.append(dot);
      }
      td.dataset.g = g;
      tr.append(td);
    }
    table.append(tr);
  }
  $('#fam-sub').textContent = '';
  const sub = $('#fam-sub');
  sub.append(`The ${shown.length} families with most bases${S.cells || S.bin ? ' among the arrays chosen' : ''}, one column for each genome: ${S.focus === 0 && S.measure === 'amount' ? 'the lengths of its arrays, added up, beside T2T-CHM13\u2019s' : MEASURES[S.measure].one}. Click a family to keep to it. `);
  const toggle = el('button', null, S.numbers ? 'Show colours' : 'Show numbers');
  toggle.style.cssText = 'font-size:12px;padding:1px 8px;border-radius:10px';
  toggle.addEventListener('click', () => { S.numbers = !S.numbers; drawFamilies(); });
  sub.append(toggle);
}

// ---------------------------------------------------------------- the headline numbers, and what is chosen

function drawTiles() {
  const box = $('#tiles'), a = A.all;
  box.textContent = '';
  // each number of a genome has beside it the same number for the control that is the same genome: what is not biology
  const tile = (value, label, floor) => {
    const t = el('div', 'card tile');
    t.append(el('div', 'value', value), el('div', 'label', label));
    if (floor) { const f = el('div', 'label', floor); f.style.marginTop = '3px'; t.append(f); }
    box.append(t);
  };
  const chosen = S.fam >= 0 || S.cells || S.bin;
  const c = FLOOR > 0 && FLOOR !== S.focus ? a.per[FLOOR] : null, cn = c ? META.genomes[FLOOR].label : '', ct = c ? a.nT[0] - c.untied[0] : 0;
  tile(fmt(a.nT[0]), chosen ? `arrays of T2T-CHM13 among those chosen; their lengths add up to ${bases(a.sumT[0])}` : `arrays of T2T-CHM13, ${bases(META.genomes[0].bases_each_once)} in arrays`);
  if (S.focus === 0) {
    tile(pct(A.everyPaired, A.autosomal), `of those on chromosomes 1 to 22 have an array at the same place in all ${PEOPLE.length} other genomes`);
    tile(pct(A.everySame, A.autosomal), 'of those have one of the very same length in all of them');
    let x = 0, d = 0, p = 0, hardly = 0, looked = 0;
    for (const g of PEOPLE) { x += a.per[g].lone[0]; d += a.per[g].differ[0]; p += a.per[g].paired[0]; hardly += a.per[g].hardly[0]; looked += a.per[g].looked[0]; }
    tile(pct(d, p), 'of pairs of arrays, one in T2T-CHM13 and one in another genome, differ in length', c ? `${cn}: ${pct(c.differ[0], c.paired[0])}` : '');
    tile(fmt(x / PEOPLE.length), 'arrays a genome, on average, with no partner in T2T-CHM13' + (looked ? `; in ${pct(hardly, looked, 0)} of those read, its sequence hardly has the repeat` : ''),
      c ? `${cn}: ${fmt(c.lone[0])}${c.looked[0] ? ', ' + pct(c.hardly[0], c.looked[0], 0) : ''}` : '');
  } else {
    const p = a.per[S.focus], name = META.genomes[S.focus].label, tied = a.nT[0] - p.untied[0];
    tile(pct(p.paired[0], tied), `have an array at the same place in ${name}`, c ? `${cn}: ${pct(c.paired[0], ct)}` : '');
    tile(pct(p.same[0], tied), 'have one with the very same unit', c ? `${cn}: ${pct(c.same[0], ct)}` : '');
    tile(pct(p.paired[0] - p.differ[0], tied), 'have one of the very same length', c ? `${cn}: ${pct(c.paired[0] - c.differ[0], ct)}` : '');
    tile(fmt(p.lone[0]), `arrays of ${name} with no partner in T2T-CHM13` + (p.looked[0] ? `; in ${pct(p.hardly[0], p.looked[0], 0)} of those read, its sequence hardly has the repeat` : ''),
      c ? `${cn}: ${fmt(c.lone[0])}${c.looked[0] ? ', ' + pct(c.hardly[0], c.looked[0], 0) : ''}` : '');
  }
}

function drawChips() {
  const box = $('#chips');
  box.textContent = '';
  const chip = (text, off) => { const c = el('span', 'chip', text); const b = el('button', null, '\u00d7'); b.title = 'Let go of this'; b.addEventListener('click', off); c.append(b); box.append(c); };
  if (S.fam >= 0) {
    chip(`family: ${familyName(S.fam)}`, () => { S.fam = -1; refresh(true); });
    const there = el('a', 'dim', 'this family on the map of T2T-CHM13 alone');      // the T2T page takes a family from its address
    there.href = `index.html#fam=${S.fam}`;
    box.append(there);
  }
  if (S.cells) chip(`units in the squares marked on the map`, () => { S.cells = null; S.cellBox = null; refresh(true); });
  if (S.bin) {
    const c = META.chroms.find((e) => S.bin[0] >= e.binFirst && S.bin[0] < e.binFirst + e.bins);
    chip(`${c.name}: ${fmt((S.bin[0] - c.binFirst) * META.bin / 1e6)} to ${fmt(Math.min(c.size, (S.bin[1] - c.binFirst) * META.bin) / 1e6)} Mb`, () => { S.bin = null; refresh(true); });
  }
  if (!box.children.length) box.append(el('span', 'dim', 'Nothing is chosen: every view shows every array. Click a genome, a family, a square of the map or a stretch of a chromosome.'));
  $('#reset').hidden = !(S.fam >= 0 || S.cells || S.bin || S.focus);
  const who = S.focus ? META.genomes[S.focus].label : `all ${G} genomes`;
  $('#map-title').textContent = S.focus ? `${META.genomes[S.focus].label} beside T2T-CHM13: ${MEASURES[S.measure].one}` : `All genomes together: ${MEASURES[S.measure].all}`;
  $('#map-sub').textContent = `One square holds the units that lie there on the map of T2T-CHM13. A grey square is the fainter the less there is in it. Showing ${who}.`;
}

// ---------------------------------------------------------------- arrays, one row each

let LOCI = [];
// The arrays that are not the same in every haplotype. An array stands high in the list if the haplotypes have many
// different lengths of it. Three kinds are left out unless asked for, since there the difference may be the reading's
// own: an array that a control shows differently from T2T-CHM13, one that is a satellite (over LONG bases in some
// haplotype), and one of which a haplotype has over four times another's (a satellite read in pieces looks like that).
function drawLoci() {
  const f = S.fam, cm = S.cells, bn = S.bin, { tfam, tcell, tbin, t_bp, t_period } = D;
  const idx = [], score = [], kinds = [];
  const seen = new Int32Array(PEOPLE.length + 1);
  let all = 0, unclear = 0;
  const LONG = (META.alleles && META.alleles.longest) || 30000;       // an array over this in any haplotype is a satellite: its alleles are not spelled
  for (let i = 0; i < N; i++) {
    if ((f >= 0 && tfam[i] !== f) || (cm && cm[tcell[i]] !== 1) || (bn && (tbin[i] < bn[0] || tbin[i] >= bn[1]))) continue;
    let lo = t_bp[i], hi = lo, gone = 0, n = 1;
    seen[0] = lo;
    for (const g of PEOPLE) {
      const k = D.kind[g][i];
      if (k >= 2) {
        const L = t_bp[i] + D.delta[g][i];
        if (L < lo) lo = L; if (L > hi) hi = L;
        let known = false;
        for (let j = 0; j < n; j++) if (seen[j] === L) { known = true; break; }
        if (!known) seen[n++] = L;
      } else if (k === 1) gone++;
    }
    if (!(hi > lo || gone)) continue;
    all++;
    let doubt = false;
    for (const g of CONTROLS) { const k = D.kind[g][i]; if (k === 1 || (k >= 2 && D.delta[g][i] !== 0)) { doubt = true; break; } }
    if (!doubt) for (const g of PEOPLE) if (D.turned[g][i]) { doubt = true; break; }
    if (doubt || hi > LONG || hi > 4 * lo) { unclear++; if (!S.unclear) continue; }
    idx.push(i); kinds.push(n);
    score.push(S.sort === 'bases' ? hi - lo : S.sort === 'share' ? (hi - lo) / lo : n * 1e7 + Math.min(9999999, (hi - lo) / t_period[i]));
  }
  const order = idx.map((_, j) => j).sort((a, b) => score[b] - score[a]).slice(0, 300);
  LOCI = order.map((j) => idx[j]);
  const spelled = (META.alleles && META.alleles.index) || {};
  const table = $('#loci-table');
  table.textContent = '';
  const head = el('tr');
  head.append(el('th', null, 'place in T2T-CHM13'), el('th', null, 'unit'), el('th', 'n', 'bases'), el('th', 'n', 'shortest to longest'), el('th', 'n', 'lengths'));
  for (const g of ORDER.slice(1)) { const th = el('th', 'g' + (CONTROLS[0] === g ? ' first-control' : ''), META.genomes[g].label); th.style.cssText = 'writing-mode:vertical-rl;transform:rotate(180deg);font-weight:500;height:112px;padding:4px 1px;white-space:nowrap'; head.append(th); }
  table.append(head);
  order.forEach((j) => {
    const i = idx[j], tr = el('tr', 'pick' + (i === S.locus ? ' on' : '')), c = META.chroms[D.tchr[i]];
    tr.dataset.i = i;
    let lo = t_bp[i], hi = lo;
    const cells = [];
    for (const g of ORDER.slice(1)) {
      const td = el('td', 'c' + (CONTROLS[0] === g ? ' first-control' : '')), dot = el('i'), k = D.kind[g][i];
      if (k >= 2) {
        const dl = D.delta[g][i], L = t_bp[i] + dl;
        if (PEOPLE.includes(g)) { if (L < lo) lo = L; if (L > hi) hi = L; }
        dot.style.background = paint(dl === 0 ? COL.same : dl < 0 ? COL.less(Math.min(1, 0.35 + Math.abs(Math.log2(L / t_bp[i])))) : COL.more(Math.min(1, 0.35 + Math.abs(Math.log2(L / t_bp[i])))));
        td.title = `${META.genomes[g].label}: ${fmt(L)} bases${k === 3 ? ', a unit alike' : k === 4 ? ', read another way' : ''}`;
      } else {
        dot.style.cssText = k === 1 ? `background:transparent;border:1px solid ${COL.axis};box-sizing:border-box` : 'background:transparent';
        td.title = `${META.genomes[g].label}: ${k === 1 ? 'no array at this place' : 'nothing ties this place to T2T-CHM13'}`;
      }
      td.append(dot); cells.push(td);
    }
    const unit = el('td', 'mono', unitText(D.t_unit[i], 24)), place = el('td', null, `${c.name}:${fmt(D.t_start[i])}`);
    place.style.whiteSpace = 'nowrap';
    if (spelled[i] !== undefined) { const mark = el('span', 'spelled', 'Aa'); mark.title = 'The alleles of this array are spelled out unit by unit'; place.append(' ', mark); }
    tr.append(place, unit, el('td', 'n', fmt(t_bp[i])), el('td', 'n', `${fmt(lo)} to ${fmt(hi)}`), el('td', 'n', String(kinds[j])), ...cells);
    table.append(tr);
  });
  const chosen = S.fam >= 0 || S.cells || S.bin;
  $('#loci-title').textContent = `Arrays of T2T-CHM13 that are not the same in every haplotype${chosen ? ', among those chosen' : ''}`;
  const sub = $('#loci-sub');
  sub.textContent = `${fmt(all)} arrays have another length in some haplotype, or are missing from one. Listed: the ${fmt(LOCI.length)} `;
  const how = el('button', null, S.sort === 'bases' ? 'furthest apart in bases' : S.sort === 'share' ? 'furthest apart for their length' : 'with most different lengths');
  how.title = 'Click to rank another way';
  how.style.cssText = 'font-size:12px;padding:1px 8px;border-radius:10px';
  how.addEventListener('click', () => { S.sort = S.sort === 'kinds' ? 'bases' : S.sort === 'bases' ? 'share' : 'kinds'; drawLoci(); });
  sub.append(how, `, T2T-CHM13 and the ${PEOPLE.length} other haplotypes counted. `);
  const keep = el('button', null, S.unclear ? 'Leave them out' : 'Show them too');
  keep.title = 'Click to put them in or leave them out.';
  keep.style.cssText = 'font-size:12px;padding:1px 8px;border-radius:10px';
  keep.addEventListener('click', () => { S.unclear = !S.unclear; drawLoci(); });
  sub.append(`${S.unclear ? 'Among them' : 'Left out'}: ${fmt(unclear)} arrays that ${CONTROLS.length ? 'a control shows differently, that ' : ''}lie in a stretch turned round in some haplotype, that are over ${fmt(LONG)} bases in one, or of which one haplotype has over four times another\u2019s; there the difference may be the reading\u2019s own. `, keep, ' ');
  sub.append('A filled mark: an array at this place, blue if shorter than T2T-CHM13\u2019s, red if longer, grey if the same. A ring: no array there. No mark: nothing ties the place to T2T-CHM13. ',
    Object.keys(spelled).length ? 'Aa: the alleles are spelled out.' : '');
}

function drawLocus() {
  const box = $('#locus'), i = S.locus;
  box.textContent = '';
  if (i < 0) { box.append(el('h3', null, 'One array in every genome'), el('div', 'dim', 'Click a row of the list of arrays, or a gene above, to see the array at that place in each genome.')); return; }
  const c = META.chroms[D.tchr[i]], u = D.t_unit[i], bp = D.t_bp[i];
  const why = META.alleles && META.alleles.named && META.alleles.named[i];
  box.append(el('h3', null, `${why ? why + ' \u00b7 ' : ''}${c.name}:${fmt(D.t_start[i])}-${fmt(D.t_start[i] + bp - 1)}`));
  const what = el('div', 'dim');
  what.style.fontSize = '12.5px';
  const spelt = D.uoff[u + 1] > D.uoff[u], many = D.unitArrays[u];          // a unit over 30 bases is not kept on the page: its letters are in the spelling below, if it has one
  what.append(`Unit of ${fmt(D.t_period[i])} bases`, ...(spelt ? [': ', el('span', 'mono', unitText(u, 80))] : []),
    `. Family: ${familyName(D.tfam[i])}. ${many === 1 ? 'No other array of T2T-CHM13 has this unit' : `${fmt(many)} arrays of T2T-CHM13 have this unit`}.`);
  box.append(what);
  let most = bp;
  for (let g = 1; g < G; g++) if (D.kind[g][i] >= 2) most = Math.max(most, bp + D.delta[g][i]);
  const rows = el('div', 'alleles');
  for (const g of ORDER) {
    const row = el('div', 'allele'), k = g ? D.kind[g][i] : 2, L = g ? bp + D.delta[g][i] : bp;
    const bar = el('div');
    bar.style.cssText = `height:10px;border-radius:0 4px 4px 0;width:${k >= 2 ? Math.max(0.5, 100 * L / most) : 0}%;background:${paint(k < 2 || L === bp ? COL.same : L < bp ? COL.less(0.7) : COL.more(0.7))}`;
    const track = el('div'); track.append(bar);
    row.append(el('div', 'name', META.genomes[g].label), track,
      el('div', 'len', k >= 2 ? fmt(L) + (k === 3 ? ' *' : k === 4 ? ' \u2020' : '') + (g && D.turned[g][i] ? ' \u21c4' : '') : k === 1 ? 'no array' : 'not tied'));
    rows.append(row);
  }
  box.append(rows);
  const note = el('div', 'dim', '* an array with a unit alike   \u2020 the same place, read with another unit   \u21c4 in a stretch that is turned round in this genome. Bars are lengths in bases; blue is shorter than T2T-CHM13\u2019s, red longer.');
  note.style.cssText = 'font-size:12px;margin-top:6px';
  box.append(note);
  const spelled = el('div'); spelled.id = 'spelled'; box.append(spelled);
  showAlleles(i);
}

// The alleles of one array, spelled unit by unit with one alphabet: written by alleles.py for some arrays only.
const chunks = new Map();
async function showAlleles(i) {
  const box = $('#spelled'), index = META.alleles && META.alleles.index;
  if (!box || !index) return;
  const where = index[i];
  if (where === undefined) { box.append(el('div', 'dim', 'This array\u2019s alleles were not spelled out: that was done for the arrays named in the write-up.')); box.firstChild.style.cssText = 'font-size:12px;margin-top:8px'; return; }
  if (!chunks.has(where)) chunks.set(where, fetch(`genomes/alleles/${where}.json`).then((r) => r.json()));
  const data = (await chunks.get(where))[i];
  if (S.locus !== i || !data) return;
  drawAlleles(box, data);
}
function drawAlleles(box, data) {
  box.textContent = '';
  const title = el('div', 'title', 'Spelled unit by unit'); title.style.cssText = 'font-weight:650;margin-top:12px';
  const sub = el('div', 'dim', `Every allele is cut into units at the same place of the unit, and each kind of unit has one letter and one shade in all genomes: A is the commonest. ${data.alphabet.length} kinds of unit in all.`);
  sub.style.fontSize = '12.5px';
  box.append(title, sub);
  const kinds = data.alphabet.length, most = Math.max(1, ...data.alleles.map((a) => (a.units ? a.units.length : 0)));
  const shade = (k) => (k === 0 ? COL.same : COL.seq(0.25 + 0.75 * (k / Math.max(1, Math.min(kinds, 12) - 1))));
  const rows = el('div', 'alleles');
  // in the order of the lanes: T2T-CHM13, the people, the controls (a genome is found by its name)
  const inOrder = ORDER.map((g) => data.alleles.find((a) => a.label === META.genomes[g].label)).filter(Boolean);
  inOrder.forEach((a) => {
    const row = el('div', 'allele'), cv = el('canvas');
    row.append(el('div', 'name', a.label), cv, el('div', 'len', a.units ? `${a.units.length} units` : a.note || ''));
    if (a.at) row.title = `${a.label}: ${a.at}${a.note ? ' (' + a.note + ')' : ''}`;       // where this allele lies in its own assembly
    rows.append(row);
    requestAnimationFrame(() => {
      const { w, h, ctx } = fit(cv, 0);
      if (!a.units) return;
      const step = Math.min(14, w / most);
      for (let j = 0; j < a.units.length; j++) {
        const k = a.units[j];
        ctx.fillStyle = paint(k < 12 ? shade(k) : rgb(COL.mute));
        ctx.fillRect(j * step, 1, Math.max(1, step - (step > 4 ? 1 : 0)), h - 2);
        if (step >= 10 && k < 62) { ctx.fillStyle = k > 5 ? '#ffffff' : COL.ink; ctx.font = '9px ui-monospace, Menlo, monospace'; ctx.textAlign = 'center'; ctx.textBaseline = 'middle'; ctx.fillText(data.alphabet[k][0], j * step + (step - 1) / 2, h / 2 + 0.5); }
      }
    });
  });
  box.append(rows);
  const key = el('div', 'alphabet');
  data.alphabet.slice(0, 12).forEach(([letter, seq, n], k) => {
    const s = el('span'), dot = el('i'); dot.style.background = paint(shade(k));
    s.append(dot, `${letter}  `, el('span', 'mono', seq.length > 44 ? seq.slice(0, 43) + '…' : seq), ` \u00d7${fmt(n)}`);
    key.append(s);
  });
  if (kinds > 12) key.append(el('span', 'dim', `and ${kinds - 12} rarer kinds, drawn grey`));
  box.append(key);
}

// ---------------------------------------------------------------- pointing and choosing

const tip = (nodes, x, y) => {
  const t = $('#tip');
  if (!nodes) { t.style.display = 'none'; return; }
  t.textContent = ''; t.append(...nodes); t.style.display = 'block';
  const r = t.getBoundingClientRect();
  t.style.left = Math.min(window.innerWidth - r.width - 8, x + 14) + 'px';
  t.style.top = Math.min(window.innerHeight - r.height - 8, y + 14) + 'px';
};
function genomeRows(view, q) {     // one line for each genome at one place of one view
  const kind = view === A.cell ? 'cell' : view === A.bin ? 'bin' : 'fam', table = el('table'), sc = scale(kind);
  const head = el('tr');
  head.append(el('td'), el('td', 'n dim', 'lengths added up'), el('td', 'n dim', 'another length'), el('td', 'n dim', 'by a unit or more'), el('td', 'n dim', 'no partner'), el('td', 'n dim', 'T2T hardly has it'));
  table.append(head);
  for (const g of ORDER) {
    const tr = el('tr'), name = el('td'), dot = el('i');
    if (g === 0) { dot.style.background = paint(COL.stage(Math.min(1, Math.log10(view.sumT[q] + 1) / 6.5))); name.append(dot, META.genomes[0].label); tr.append(name, el('td', 'n', bases(view.sumT[q])), el('td', 'n', `${fmt(view.nT[q])} arrays`), el('td'), el('td'), el('td')); table.append(tr); continue; }
    const p = view.per[g], r = reading(view, g, q);
    dot.style.background = Number.isNaN(r[0]) ? 'transparent' : paint(colour(r[0], S.focus === 0 ? scaleFor(g, kind) : sc));
    name.append(dot, META.genomes[g].label);
    if (g === S.focus) name.style.fontWeight = '650';
    tr.append(name, el('td', 'n', bases(p.sum[q] + p.xsum[q])), el('td', 'n', p.paired[q] ? `${fmt(p.differ[q])} of ${fmt(p.paired[q])}` : ''),
      el('td', 'n', p.paired[q] ? fmt(p.byUnit[q]) : ''), el('td', 'n', p.lone[q] ? fmt(p.lone[q]) : ''), el('td', 'n', p.hardly[q] ? fmt(p.hardly[q]) : ''));
    table.append(tr);
  }
  return table;
}

const drag = { on: false, view: '', x0: 0, y0: 0, x1: 0, y1: 0 };
function mapEvents() {
  const cv = $('#c-map');
  const cellAt = (ev) => { const r = cv.getBoundingClientRect(), s = r.width / CX; return [Math.max(0, Math.min(CX - 1, Math.floor((ev.clientX - r.left) / s))), Math.max(0, Math.min(CY - 1, Math.floor((ev.clientY - r.top) / s))), ev.clientX - r.left, ev.clientY - r.top]; };
  cv.addEventListener('pointerdown', (ev) => { const [, , x, y] = cellAt(ev); Object.assign(drag, { on: true, view: 'map', x0: x, y0: y, x1: x, y1: y }); cv.setPointerCapture(ev.pointerId); });
  cv.addEventListener('pointermove', (ev) => {
    const [cx, cy, x, y] = cellAt(ev);
    if (drag.on) { drag.x1 = x; drag.y1 = y; LIT = null; drawMap(); tip(null); return; }
    const sign = NAMES.find((s) => x >= s.box[0] && x <= s.box[2] && y >= s.box[1] && y <= s.box[3]);
    if (sign) {                                              // a family's name: every genome for that family, as in the list of families
      const head = el('div');
      head.append(el('b', null, familyName(sign.fam)), el('span', 'dim', '  click to keep to this family'));
      tip([head, genomeRows(A.fam, sign.fam)], ev.clientX, ev.clientY);
      if (!LIT || LIT.fam !== sign.fam) light('fam', rowsOfFamily(sign.fam), { fam: sign.fam, name: familyName(sign.fam) });
      return;
    }
    // the nearest square that holds something, within two squares
    let best = -1, far = 9;
    for (let dy = -2; dy <= 2; dy++) for (let dx = -2; dx <= 2; dx++) {
      const X = cx + dx, Y = cy + dy;
      if (X < 0 || Y < 0 || X >= CX || Y >= CY) continue;
      const q = Y * CX + X, d = dx * dx + dy * dy;
      if (d < far && (A.cell.nT[q] > 0 || hasExtras(q))) { best = q; far = d; }
    }
    if (best < 0) { tip(null); unlight(); return; }
    if (!LIT || LIT.at !== best) {                         // the chromosomes light up where the arrays of the units around this square lie
      const X = best % CX, Y = Math.floor(best / CX), x0 = Math.max(0, X - 2), x1 = Math.min(CX - 1, X + 2), y0 = Math.max(0, Y - 2), y1 = Math.min(CY - 1, Y + 2), keys = [];
      for (let yy = y0; yy <= y1; yy++) for (let xx = x0; xx <= x1; xx++) keys.push(yy * CX + xx);
      light('map', rowsOf(D.byCell, keys), { at: best, lens: [x0, y0, x1, y1] });
    }
    const a = D.cellFirst[best], b = D.cellFirst[best + 1];
    const units = Array.from(D.cellUnits.subarray(a, b)).sort((p, q) => D.unitArrays[q] - D.unitArrays[p]);
    const head = el('div');
    head.append(el('b', null, `${fmt(b - a)} unit${b - a === 1 ? '' : 's'} of the map here`), units.length ? ': ' : '',
      ...units.slice(0, 3).flatMap((u, j) => [j ? ', ' : '', el('span', 'mono', unitText(u, 26))]), units.length > 3 ? ' and others' : '');
    const fam = units.length ? el('div', 'dim', `Family of the first: ${familyName(D.ufam[units[0]])}`) : el('div');
    tip([head, fam, genomeRows(A.cell, best)], ev.clientX, ev.clientY);
  });
  cv.addEventListener('pointerleave', () => { tip(null); unlight(); });
  cv.addEventListener('pointerup', (ev) => {
    if (!drag.on) return;
    drag.on = false;
    const sign = Math.abs(drag.x1 - drag.x0) < 3 && Math.abs(drag.y1 - drag.y0) < 3 && NAMES.find((q) => drag.x1 >= q.box[0] && drag.x1 <= q.box[2] && drag.y1 >= q.box[1] && drag.y1 <= q.box[3]);
    if (sign) { S.fam = S.fam === sign.fam ? -1 : sign.fam; refresh(true); return; }
    const r = cv.getBoundingClientRect(), s = r.width / CX;
    let x0 = Math.floor(Math.min(drag.x0, drag.x1) / s), x1 = Math.floor(Math.max(drag.x0, drag.x1) / s), y0 = Math.floor(Math.min(drag.y0, drag.y1) / s), y1 = Math.floor(Math.max(drag.y0, drag.y1) / s);
    if (x1 - x0 < 2 && y1 - y0 < 2) { x0 -= 2; x1 += 2; y0 -= 2; y1 += 2; }      // a click takes the squares around it
    x0 = Math.max(0, x0); y0 = Math.max(0, y0); x1 = Math.min(CX - 1, x1); y1 = Math.min(CY - 1, y1);
    const mask = new Uint8Array(NCELL);
    for (let y = y0; y <= y1; y++) for (let x = x0; x <= x1; x++) mask[y * CX + x] = 1;
    S.cells = mask; S.cellBox = [x0, y0, x1, y1];
    refresh(true);
  });
}
function hasExtras(q) { for (let g = 1; g < G; g++) if (A.cell.per[g].extras[q]) return true; return false; }

function chrEvents() {
  const cv = $('#c-chr');
  const at = (ev) => {
    const r = cv.getBoundingClientRect(), x = ev.clientX - r.left, y = ev.clientY - r.top, rowH = G * (CHR.lane + CHR.gap);
    for (const row of CHR.rows) {
      if (y >= row.y0 - 3 && y <= row.y0 + rowH + 3 && x >= row.x0 && x <= row.x0 + row.c.bins * CHR.perBin) return { row, b: Math.min(row.c.bins - 1, Math.floor((x - row.x0) / CHR.perBin)) };
    }
    return null;
  };
  cv.addEventListener('pointermove', (ev) => {
    const hit = at(ev);
    if (!hit) { tip(null); unlight(); return; }
    const q = hit.row.c.binFirst + hit.b, head = el('div'), name = `${hit.row.c.name}: ${fmt(hit.b * META.bin / 1e6)} to ${fmt(Math.min(hit.row.c.size, (hit.b + 1) * META.bin) / 1e6)} Mb`;
    head.append(el('b', null, name));
    const from = hit.b * META.bin, to = from + META.bin, turned = PEOPLE.filter((g) => ((META.genomes[g].turned || {}).stretches || []).some(([c, a, b]) => c === hit.row.c.name && a < to && b >= from));
    const more = turned.length ? [el('div', 'dim', `Runs the other way here in ${turned.map((g) => META.genomes[g].label).join(', ')}.`)] : [];
    tip([head, ...more, genomeRows(A.bin, q)], ev.clientX, ev.clientY);
    if (!LIT || LIT.at !== q || LIT.from !== 'chr') light('chr', rowsOf(D.byBin, [q]), { at: q, name });     // the map lights up with the units of the arrays there
  });
  cv.addEventListener('pointerleave', () => { tip(null); unlight(); });
  cv.addEventListener('click', (ev) => {
    const hit = at(ev);
    if (!hit) return;
    const lo = Math.max(hit.row.c.binFirst, hit.row.c.binFirst + hit.b - 1), hi = Math.min(hit.row.c.binFirst + hit.row.c.bins, hit.row.c.binFirst + hit.b + 2);
    S.bin = S.bin && S.bin[0] === lo ? null : [lo, hi];
    refresh(true);
  });
}

function tableEvents() {
  $('#fam-table').addEventListener('click', (ev) => {
    const tr = ev.target.closest('tr.pick');
    if (!tr) return;
    const f = Number(tr.dataset.fam);
    S.fam = S.fam === f ? -1 : f;
    refresh(true);
  });
  $('#fam-table').addEventListener('pointermove', (ev) => {
    const tr = ev.target.closest('tr.pick');
    if (!tr) { tip(null); unlight(); return; }
    const f = Number(tr.dataset.fam), head = el('div');
    if (!LIT || LIT.fam !== f) light('fam', rowsOfFamily(f), { fam: f, name: familyName(f) });
    head.append(el('b', null, familyName(f)));
    const about = META.described[f] && META.described[f].about ? el('div', 'dim', META.described[f].about) : el('div', 'dim', `${fmt(META.familyUnits[f])} units of the map`);
    tip([head, about, genomeRows(A.fam, f)], ev.clientX, ev.clientY);
  });
  $('#fam-table').addEventListener('pointerleave', () => { tip(null); unlight(); });
  $('#loci-table').addEventListener('click', (ev) => {
    const tr = ev.target.closest('tr.pick');
    if (!tr) return;
    S.locus = Number(tr.dataset.i);
    for (const row of $('#loci-table').querySelectorAll('tr.on')) row.classList.remove('on');
    tr.classList.add('on');
    drawLocus();
  });
  $('#measure').addEventListener('click', (ev) => {
    const b = ev.target.closest('button');
    if (!b) return;
    S.measure = b.dataset.m;
    for (const other of $('#measure').children) other.setAttribute('aria-pressed', String(other === b));
    refresh(false);
  });
  $('#reset').addEventListener('click', () => { S.fam = -1; S.cells = null; S.cellBox = null; S.bin = null; S.focus = 0; refresh(true); });
}

function buildStarts() {            // a few places to go to with one click, each chosen and worded by build.py from a count
  const box = $('#starts'), list = META.starts || [];
  if (!list.length) { box.hidden = true; return; }
  box.append(el('span', 'dim', 'Places to start:'));
  for (const s of list) {
    const b = el('button', 'start');
    b.append(el('b', null, s.title), el('span', 'dim', ` ${s.text}`));
    b.addEventListener('click', () => {
      S.fam = -1; S.cells = null; S.cellBox = null; S.bin = null;
      if (s.fam !== undefined) S.fam = s.fam;
      if (s.bin) S.bin = s.bin;
      if (s.locus !== undefined) S.locus = s.locus;
      refresh(true);
      $(s.locus !== undefined ? '#locus' : s.fam !== undefined ? '#one' : '#views').scrollIntoView({ behavior: 'smooth', block: s.locus !== undefined ? 'center' : 'start' });
    });
    box.append(b);
  }
}

function buildGenes() {             // the arrays inside well-known genes, one click away
  const box = $('#genes'), named = (META.alleles && META.alleles.named) || {};
  const rows = Object.entries(named).map(([row, why]) => ({ row: Number(row), gene: why.split(':')[0], why })).sort((a, b) => a.gene.localeCompare(b.gene));
  if (!rows.length) { box.hidden = true; return; }
  box.append(el('span', 'dim', 'Repeats in well-known genes:'));
  for (const r of rows) {
    const b = el('button', null, r.gene);
    b.title = r.why;
    b.style.cssText = 'font-size:12.5px;padding:2px 9px;border-radius:12px';
    b.addEventListener('click', () => { S.locus = r.row; for (const row of $('#loci-table').querySelectorAll('tr.on')) row.classList.remove('on'); for (const other of box.querySelectorAll('button')) other.setAttribute('aria-pressed', String(other === b)); drawLocus(); $('#locus').scrollIntoView({ block: 'nearest' }); });
    box.append(b);
  }
}

// ---------------------------------------------------------------- putting it together

function refresh(recount) {
  LIT = null;
  if (css('--surface') !== COL.surface) theme();           // the look changed between light and dark and nobody said so

  if (recount) count();
  pictures.clear();
  drawTiles(); drawChips(); drawScale(); drawGenomes(); drawMap(); drawFamilies(); drawChr();
  if (recount) { drawLoci(); drawLocus(); }
}

async function main() {
  if (typeof DecompressionStream === 'undefined') throw new Error('this browser cannot unpack the data (it has no DecompressionStream). Any browser from 2023 or later can.');
  META = await (await fetch('genomes/meta.json')).json();
  const names = Object.keys(META.columns);
  let fetched = 0;
  const got = await Promise.all(names.map((name) => column(name).then((values) => { fetched++; $('#loading').textContent = `Fetching the genomes: ${fetched} of ${names.length} columns\u2026`; return values; })));
  names.forEach((name, k) => { D[name] = got[k]; });
  prepare();
  theme();
  buildGenomes(); buildGenes(); buildStarts();
  $('#loading').hidden = true; $('#app').hidden = false;
  mapEvents(); chrEvents(); tableEvents();
  refresh(true);
  let wait = 0;
  window.addEventListener('resize', () => { clearTimeout(wait); wait = setTimeout(() => refresh(false), 120); });
  window.matchMedia('(prefers-color-scheme: dark)').addEventListener('change', () => { theme(); refresh(false); drawLoci(); drawLocus(); });
  window.GENOMES = { META, D, S, get A() { return A; }, refresh };
}

main().catch((error) => { $('#loading').textContent = `The page could not be drawn: ${error.message}`; throw error; });
