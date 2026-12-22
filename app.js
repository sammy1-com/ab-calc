// A/B test calculator. Everything is computed in the browser, no libraries.

// ---------- maths ----------

// erf via Abramowitz and Stegun 7.1.26 (max error about 1.5e-7, plenty for a p-value)
function erf(x) {
  const sign = x < 0 ? -1 : 1;
  x = Math.abs(x);
  const t = 1 / (1 + 0.3275911 * x);
  const poly = ((((1.061405429 * t - 1.453152027) * t + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t;
  return sign * (1 - poly * Math.exp(-x * x));
}
const normCdf = (z) => 0.5 * (1 + erf(z / Math.SQRT2));

// Inverse normal CDF (Acklam's rational approximation)
function normInv(p) {
  const a = [-39.69683028665376, 220.9460984245205, -275.9285104469687, 138.357751867269, -30.66479806614716, 2.506628277459239];
  const b = [-54.47609879822406, 161.5858368580409, -155.6989798598866, 66.80131188771972, -13.28068155288572];
  const c = [-0.007784894002430293, -0.3223964580411365, -2.400758277161838, -2.549732539343734, 4.374664141464968, 2.938163982698783];
  const d = [0.007784695709041462, 0.3224671290700398, 2.445134137142996, 3.754408661907416];
  const lo = 0.02425;
  let q, r;
  if (p < lo) {
    q = Math.sqrt(-2 * Math.log(p));
    return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
  }
  if (p > 1 - lo) return -normInv(1 - p);
  q = p - 0.5;
  r = q * q;
  return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1);
}

// Seeded PRNG so the Monte Carlo number is the same every time.
function mulberry32(a) {
  return function () {
    a |= 0; a = (a + 0x6D2B79F5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

function makeSampler(seed) {
  const rand = mulberry32(seed);
  const normal = () => Math.sqrt(-2 * Math.log(1 - rand())) * Math.cos(2 * Math.PI * rand());
  // Marsaglia and Tsang gamma sampler, shape >= 1 (always true here: 1 + count)
  function gamma(shape) {
    const d = shape - 1 / 3, c = 1 / Math.sqrt(9 * d);
    for (;;) {
      let x, v;
      do { x = normal(); v = 1 + c * x; } while (v <= 0);
      v = v * v * v;
      const u = rand();
      if (u < 1 - 0.0331 * x ** 4 || Math.log(u) < 0.5 * x * x + d * (1 - v + Math.log(v))) return d * v;
    }
  }
  return (alpha, beta) => {
    const x = gamma(alpha), y = gamma(beta);
    return x / (x + y);
  };
}

function probBBeatsA(a, b, draws = 20000) {
  const beta = makeSampler(20240601);
  let wins = 0;
  for (let i = 0; i < draws; i++) {
    const pa = beta(1 + a.c, 1 + a.n - a.c);
    const pb = beta(1 + b.c, 1 + b.n - b.c);
    if (pb > pa) wins++;
  }
  return wins / draws;
}

// log gamma (Lanczos) for drawing the Beta density
function lgamma(x) {
  const g = [76.18009172947146, -86.50532032941677, 24.01409824083091, -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5];
  let y = x, tmp = x + 5.5;
  tmp -= (x + 0.5) * Math.log(tmp);
  let ser = 1.000000000190015;
  for (const gj of g) ser += gj / ++y;
  return -tmp + Math.log(2.5066282746310005 * ser / x);
}
function betaPdf(x, al, be) {
  if (x <= 0 || x >= 1) return 0;
  return Math.exp(lgamma(al + be) - lgamma(al) - lgamma(be) + (al - 1) * Math.log(x) + (be - 1) * Math.log(1 - x));
}

function analyse(a, b) {
  const ra = a.c / a.n, rb = b.c / b.n;
  const pooled = (a.c + b.c) / (a.n + b.n);
  const sePooled = Math.sqrt(pooled * (1 - pooled) * (1 / a.n + 1 / b.n));
  const diff = rb - ra;
  const z = sePooled > 0 ? diff / sePooled : NaN;
  const p = isNaN(z) ? NaN : 2 * (1 - normCdf(Math.abs(z)));
  // the interval uses the unpooled SE, since we are not assuming the rates are equal
  const seDiff = Math.sqrt(ra * (1 - ra) / a.n + rb * (1 - rb) / b.n);
  const zc = normInv(0.975);
  return {
    ra, rb, diff, z, p,
    lift: ra > 0 ? diff / ra : NaN,
    ci: [diff - zc * seDiff, diff + zc * seDiff],
    pbeat: probBBeatsA(a, b),
  };
}

// Standard two-proportion sample size per variant.
function sampleSize(base, relLift, alpha, power) {
  const p1 = base, p2 = base * (1 + relLift);
  const pbar = (p1 + p2) / 2;
  const za = normInv(1 - alpha / 2), zb = normInv(power);
  const top = za * Math.sqrt(2 * pbar * (1 - pbar)) + zb * Math.sqrt(p1 * (1 - p1) + p2 * (1 - p2));
  return Math.ceil((top * top) / ((p2 - p1) ** 2));
}

// ---------- formatting ----------
const $ = (id) => document.getElementById(id);
const pct = (x, dp = 2) => (x * 100).toFixed(dp) + "%";
const signedPct = (x, dp = 2) => (x >= 0 ? "+" : "-") + Math.abs(x * 100).toFixed(dp) + "%";
const fmtInt = (n) => n.toLocaleString("en-US");

// ---------- result tab ----------
function readArm(prefix) {
  return { n: Number($(prefix + "-n").value), c: Number($(prefix + "-c").value) };
}
function validArm(arm, name) {
  if (!Number.isInteger(arm.n) || !Number.isInteger(arm.c)) return `${name}: use whole numbers.`;
  if (arm.n < 1) return `${name}: visitors must be at least 1.`;
  if (arm.c < 0) return `${name}: conversions cannot be negative.`;
  if (arm.c > arm.n) return `${name}: conversions cannot exceed visitors.`;
  return "";
}

function updateResult() {
  const a = readArm("a"), b = readArm("b");
  const err = validArm(a, "A") || validArm(b, "B");
  $("error").hidden = !err;
  $("error").textContent = err;
  $("output").hidden = !!err;
  if (err) return;

  const r = analyse(a, b);
  $("rate-a").textContent = pct(r.ra);
  $("rate-b").textContent = pct(r.rb);
  $("lift").textContent = isNaN(r.lift) ? "n/a (A has no conversions)" : signedPct(r.lift, 1);
  $("ci").textContent = `${signedPct(r.diff)} (${signedPct(r.ci[0])} to ${signedPct(r.ci[1])})`;
  $("pval").textContent = isNaN(r.p) ? "n/a" : r.p < 0.0001 ? "< 0.0001" : r.p.toFixed(4);
  $("pbeat").textContent = pct(r.pbeat, 1);

  const v = $("verdict");
  v.className = "verdict";
  if (isNaN(r.p) || r.p >= 0.05) {
    v.textContent = "Not enough evidence of a difference.";
  } else if (r.diff > 0) {
    v.textContent = "Evidence that B is higher.";
    v.classList.add("up");
  } else {
    v.textContent = "Evidence that B is lower.";
    v.classList.add("down");
  }
  drawPlot(a, b);
}

function drawPlot(a, b) {
  const W = 640, H = 260, L = 16, R = 16, T = 34, B = 34;
  const arms = [
    { al: 1 + a.c, be: 1 + a.n - a.c, cls: "a", col: "#a8402f", name: "A" },
    { al: 1 + b.c, be: 1 + b.n - b.c, cls: "b", col: "#1f3f6e", name: "B" },
  ];
  // x range: wide enough for both posteriors (mean +/- 4.5 sd)
  let lo = 1, hi = 0;
  arms.forEach((m) => {
    const mean = m.al / (m.al + m.be);
    const sd = Math.sqrt(mean * (1 - mean) / (m.al + m.be + 1));
    m.mean = mean;
    lo = Math.min(lo, mean - 4.5 * sd);
    hi = Math.max(hi, mean + 4.5 * sd);
  });
  lo = Math.max(0, lo); hi = Math.min(1, hi);
  const N = 200;
  const xs = Array.from({ length: N + 1 }, (_, i) => lo + ((hi - lo) * i) / N);
  arms.forEach((m) => (m.ys = xs.map((x) => betaPdf(x, m.al, m.be))));
  const ymax = Math.max(...arms.flatMap((m) => m.ys)) || 1;
  const sx = (x) => L + ((x - lo) / (hi - lo)) * (W - L - R);
  const sy = (y) => H - B - (y / ymax) * (H - B - T);

  let s = "";
  // x ticks
  const step = niceStep((hi - lo) / 5);
  for (let t = Math.ceil(lo / step) * step; t <= hi + 1e-9; t += step) {
    s += `<line x1="${sx(t)}" x2="${sx(t)}" y1="${H - B}" y2="${H - B + 5}" stroke="#5d6772"/>`;
    s += `<text x="${sx(t)}" y="${H - B + 20}" text-anchor="middle">${(t * 100).toFixed(step < 0.01 ? 1 : 0)}%</text>`;
  }
  s += `<line x1="${L}" x2="${W - R}" y1="${H - B}" y2="${H - B}" stroke="#1d2733"/>`;
  arms.forEach((m) => {
    const pts = xs.map((x, i) => `${sx(x).toFixed(1)},${sy(m.ys[i]).toFixed(1)}`).join(" ");
    s += `<polygon points="${sx(xs[0])},${H - B} ${pts} ${sx(xs[N])},${H - B}" fill="${m.col}" fill-opacity="0.22" stroke="${m.col}" stroke-width="2"/>`;
  });
  arms.forEach((m, i) => {
    const mx = sx(m.mean);
    s += `<line x1="${mx}" x2="${mx}" y1="${T - 8}" y2="${H - B}" stroke="${m.col}" stroke-dasharray="4 4"/>`;
    // labels sit on the outer side of their dashed line so they do not collide
    const left = arms[0].mean <= arms[1].mean ? i === 0 : i === 1;
    s += `<text class="label-${m.cls}" x="${mx + (left ? -6 : 6)}" y="${T - 14}" text-anchor="${left ? "end" : "start"}">${m.name} ${pct(m.mean)}</text>`;
  });
  $("plot").innerHTML = s;
}
function niceStep(raw) {
  const pow = Math.pow(10, Math.floor(Math.log10(raw)));
  const f = raw / pow;
  return (f < 1.5 ? 1 : f < 3.5 ? 2 : f < 7.5 ? 5 : 10) * pow;
}

// ---------- sample size tab ----------
function updateSize() {
  const base = Number($("s-base").value) / 100;
  const mde = Number($("s-mde").value) / 100;
  const daily = Number($("s-daily").value);
  let err = "";
  if (!(base > 0 && base < 1)) err = "Baseline rate must be between 0 and 100%.";
  else if (!(mde > 0)) err = "Minimum lift must be above 0.";
  else if (base * (1 + mde) >= 1) err = "Baseline times (1 + lift) must stay below 100%.";
  $("size-error").hidden = !err;
  $("size-error").textContent = err;
  $("size-out").hidden = !!err;
  if (err) return;

  const n = sampleSize(base, mde, Number($("s-alpha").value), Number($("s-power").value));
  $("n-per").textContent = fmtInt(n);
  $("n-total").textContent = fmtInt(2 * n);
  $("n-days").textContent = daily > 0 ? `${fmtInt(Math.ceil((2 * n) / daily))} days` : "enter daily visitors";
}

// ---------- tabs ----------
const tabs = [$("tab-result"), $("tab-size")];
function selectTab(i) {
  tabs.forEach((t, j) => {
    t.setAttribute("aria-selected", String(i === j));
    t.tabIndex = i === j ? 0 : -1;
    $(t.getAttribute("aria-controls")).hidden = i !== j;
  });
  tabs[i].focus();
}
tabs.forEach((t, i) => {
  t.addEventListener("click", () => selectTab(i));
  t.addEventListener("keydown", (e) => {
    if (e.key === "ArrowRight") selectTab((i + 1) % tabs.length);
    if (e.key === "ArrowLeft") selectTab((i + tabs.length - 1) % tabs.length);
  });
});

["a-n", "a-c", "b-n", "b-c"].forEach((id) => $(id).addEventListener("input", updateResult));
["s-base", "s-mde", "s-alpha", "s-power", "s-daily"].forEach((id) => $(id).addEventListener("input", updateSize));
updateResult();
updateSize();
