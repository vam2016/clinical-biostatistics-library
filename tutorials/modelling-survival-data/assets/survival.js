/* ============================================================
   survival.js — 生存分析教学计算库 + 轻量 SVG 绘图
   纯浏览器端，无依赖。所有估计量均在页面内实时计算。
   ============================================================ */
(function (global) {
  "use strict";

  /* ---------- 基础分布函数 ---------- */

  // erf 近似 (Abramowitz & Stegun 7.1.26)
  function erf(x) {
    const s = Math.sign(x);
    x = Math.abs(x);
    const t = 1 / (1 + 0.3275911 * x);
    const y =
      1 -
      ((((1.061405429 * t - 1.453152027) * t + 1.421413741) * t -
        0.284496736) *
        t +
        0.254829592) *
        t *
        Math.exp(-x * x);
    return s * y;
  }

  const pnorm = (z) => 0.5 * (1 + erf(z / Math.SQRT2));

  // 标准正态分位数 (Acklam 近似 + 一步 Halley 修正)
  function qnorm(p) {
    if (p <= 0 || p >= 1) return p <= 0 ? -Infinity : Infinity;
    const a = [-3.969683028665376e1, 2.209460984245205e2, -2.759285104469687e2,
      1.38357751867269e2, -3.066479806614716e1, 2.506628277459239];
    const b = [-5.447609879822406e1, 1.615858368580409e2, -1.556989798598866e2,
      6.680131188771972e1, -1.328068155288572e1];
    const c = [-7.784894002430293e-3, -3.223964580411365e-1, -2.400758277161838,
      -2.549732539343734, 4.374664141464968, 2.938163982698783];
    const d = [7.784695709041462e-3, 3.224671290700398e-1, 2.445134137142996,
      3.754408661907416];
    const pl = 0.02425;
    let q, r;
    if (p < pl) {
      q = Math.sqrt(-2 * Math.log(p));
      return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
        ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
    }
    if (p <= 1 - pl) {
      q = p - 0.5; r = q * q;
      return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q /
        (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1);
    }
    q = Math.sqrt(-2 * Math.log(1 - p));
    return -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
      ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
  }

  // log Γ (Lanczos)
  function lgamma(x) {
    const g = [76.18009172947146, -86.50532032941677, 24.01409824083091,
      -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5];
    let y = x, tmp = x + 5.5;
    tmp -= (x + 0.5) * Math.log(tmp);
    let ser = 1.000000000190015;
    for (let j = 0; j < 6; j++) ser += g[j] / ++y;
    return -tmp + Math.log((2.5066282746310005 * ser) / x);
  }

  // 正则化下不完全 gamma P(a,x)
  function lowerGamma(a, x) {
    if (x < 0) return 0;
    if (x === 0) return 0;
    if (x < a + 1) {
      let ap = a, sum = 1 / a, del = sum;
      for (let n = 0; n < 300; n++) {
        ap++; del *= x / ap; sum += del;
        if (Math.abs(del) < Math.abs(sum) * 1e-14) break;
      }
      return sum * Math.exp(-x + a * Math.log(x) - lgamma(a));
    }
    // 连分式 Q(a,x)
    let b = x + 1 - a, c = 1 / 1e-300, d = 1 / b, h = d;
    for (let i = 1; i < 300; i++) {
      const an = -i * (i - a);
      b += 2;
      d = an * d + b; if (Math.abs(d) < 1e-300) d = 1e-300;
      c = b + an / c; if (Math.abs(c) < 1e-300) c = 1e-300;
      d = 1 / d;
      const del = d * c; h *= del;
      if (Math.abs(del - 1) < 1e-14) break;
    }
    return 1 - Math.exp(-x + a * Math.log(x) - lgamma(a)) * h;
  }

  const pchisq = (x, df) => (x <= 0 ? 0 : lowerGamma(df / 2, x / 2));

  function pchisqUpper(x, df) { return 1 - pchisq(x, df); }

  // 两参数 Weibull 等分布的百分位
  const fmt = (v, d = 3) =>
    v === null || v === undefined || Number.isNaN(v) ? "—" :
      Math.abs(v) >= 1000 ? v.toFixed(0) : v.toFixed(d);

  /* ---------- Kaplan–Meier ---------- */

  /**
   * @param {number[]} times  观测时间
   * @param {number[]} status 1=事件, 0=删失
   */
  function km(times, status) {
    const n0 = times.length;
    const idx = times.map((t, i) => i).sort((a, b) => times[a] - times[b]);
    const uniq = [...new Set(idx.map((i) => times[i]))].sort((a, b) => a - b);
    let atRisk = n0, cum = 1, cumVar = 0;
    const steps = [{ t: 0, S: 1, se: 0, lo: 1, hi: 1, n: n0, d: 0, c: 0 }];
    for (const t of uniq) {
      let d = 0, c = 0;
      for (const i of idx) {
        if (times[i] !== t) continue;
        if (status[i] === 1) d++; else c++;
      }
      const n = atRisk;
      if (d > 0) {
        cum *= (n - d) / n;
        if (n - d > 0) cumVar += d / (n * (n - d));
      }
      const se = cum * Math.sqrt(cumVar);
      // log-log 置信区间（默认）
      let lo = cum, hi = cum;
      if (cum > 0 && cum < 1 && cumVar > 0) {
        const seLogLog = Math.sqrt(cumVar) / Math.abs(Math.log(cum));
        const theta = Math.exp(qnorm(0.975) * seLogLog);
        lo = Math.pow(cum, theta);
        hi = Math.pow(cum, 1 / theta);
      } else { lo = cum; hi = cum; }
      steps.push({ t, S: cum, se, lo: Math.max(0, lo), hi: Math.min(1, hi), n, d, c, atRisk: n });
      atRisk -= d + c;
    }
    // 中位数
    let median = null;
    for (const s of steps) if (s.S <= 0.5) { median = s.t; break; }
    const lastT = steps[steps.length - 1].t;
    return { steps, median, n: n0, events: status.reduce((a, b) => a + b, 0), lastT, censored: n0 - status.reduce((a,b)=>a+b,0) };
  }

  /** Nelson–Aalen 累积风险 */
  function nelsonAalen(times, status) {
    const uniq = [...new Set(times)].sort((a, b) => a - b);
    let atRisk = times.length, H = 0;
    const steps = [{ t: 0, H: 0, S: 1 }];
    for (const t of uniq) {
      let d = 0, c = 0;
      for (let i = 0; i < times.length; i++) {
        if (times[i] !== t) continue;
        if (status[i] === 1) d++; else c++;
      }
      if (d > 0) H += d / atRisk;
      steps.push({ t, H, S: Math.exp(-H) });
      atRisk -= d + c;
    }
    return { steps };
  }

  /** Greenwood 方差 / log-log 区间已在 km 中给出 */

  /* ---------- log-rank ---------- */

  /**
   * @param {number[]} times
   * @param {number[]} status
   * @param {Array<string|number>} group
   */
  function logrank(times, status, group) {
    const levels = [...new Set(group)];
    if (levels.length < 2) return null;
    const g0 = levels[0];
    const uniq = [...new Set(times)].sort((a, b) => a - b);
    let U = 0, V = 0, O = 0, E = 0;
    const rows = [];
    for (const t of uniq) {
      let n1 = 0, n2 = 0, d1 = 0, d2 = 0;
      for (let i = 0; i < times.length; i++) {
        const inG = group[i] === g0;
        if (times[i] >= t) { if (inG) n1++; else n2++; }
        if (times[i] === t && status[i] === 1) { if (inG) d1++; else d2++; }
      }
      const n = n1 + n2, d = d1 + d2;
      if (d === 0) continue;
      const e1 = (n1 * d) / n;
      const v1 = n > 1 ? (n1 * n2 * d * (n - d)) / (n * n * (n - 1)) : 0;
      U += d1 - e1; V += v1; O += d1; E += e1;
      rows.push({ t, n1, n2, d1, d2, d, e1, v1 });
    }
    const chi2 = V > 0 ? (U * U) / V : 0;
    return { U, V, chi2, p: pchisqUpper(chi2, 1), obs: O, exp: E, levels, rows };
  }

  /** 趋势检验（log-rank for trend），scores 为各组得分 */
  function logrankTrend(times, status, group, scores) {
    const uniq = [...new Set(times)].sort((a, b) => a - b);
    let U = 0, V = 0;
    for (const t of uniq) {
      const nBy = {}, dBy = {};
      let n = 0, d = 0;
      for (let i = 0; i < times.length; i++) {
        const g = group[i];
        if (times[i] >= t) { nBy[g] = (nBy[g] || 0) + 1; n++; }
        if (times[i] === t && status[i] === 1) { dBy[g] = (dBy[g] || 0) + 1; d++; }
      }
      if (d === 0) continue;
      let sumS = 0, sumS2 = 0, sumDS = 0;
      for (const g of Object.keys(nBy)) {
        const sg = scores[g] ?? 0;
        sumS += nBy[g] * sg;
        sumS2 += nBy[g] * sg * sg;
        sumDS += (dBy[g] || 0) * sg;
      }
      const meanS = sumS / n;
      U += sumDS - d * meanS;
      if (n > 1) {
        V += (d * (n - d) / (n * (n - 1))) * (sumS2 - n * meanS * meanS);
      }
    }
    const chi2 = V > 0 ? (U * U) / V : 0;
    return { U, V, chi2, p: pchisqUpper(chi2, 1) };
  }

  /* ---------- Cox 比例风险模型 ---------- */

  /**
   * 拟合 Cox 模型。
   * opts.ties: "efron"（默认，与 R 的 ties="efron" 一致）或 "breslow"（原书所用）。
   * 返回的 baseH 为 Breslow 型基线累积风险，baseKP 为 Kalbfleisch–Prentice 基线
   * （即式 (3.19)–(3.23) 的 ξ_j 解），baseS 为对应的基线生存函数。
   */
  function coxFit(rows, covNames, opts = {}) {
    const n = rows.length;
    const p = covNames.length;
    const ties = opts.ties === "breslow" ? "breslow" : "efron";
    const X = rows.map((r) => covNames.map((c) => Number(r[c])));
    const time = rows.map((r) => Number(r.time));
    const status = rows.map((r) => Number(r.status));
    let beta = new Array(p).fill(0);

    // 分层 Cox（式 3.33）：各层有自己的基线风险，β 在各层间相同。
    // 不指定 strata 时只有一层，行为与普通 Cox 完全一致。
    const stratumOf = opts.strata
      ? rows.map((r) => String(r[opts.strata]))
      : new Array(n).fill("_");
    const strataList = [...new Set(stratumOf)];
    const strataIdx = strataList.map((g) =>
      stratumOf.map((v, i) => (v === g ? i : -1)).filter((i) => i >= 0)
    );
    const uniqT = [...new Set(time)].sort((a, b) => a - b);

    function evaluate(b) {
      let ll = 0;
        const grad = new Array(p).fill(0);
        const hess = Array.from({ length: p }, () => new Array(p).fill(0));
        for (const idx of strataIdx) {
          const tset = [...new Set(idx.map((i) => time[i]))].sort((a, b) => a - b);
          for (const t of tset) {
            const D = [], R = [];
            for (const i of idx) {
              if (time[i] === t && status[i] === 1) D.push(i);
              if (time[i] >= t) R.push(i);
            }
            if (D.length === 0) continue;
          const d = D.length;
          const eta = X.map((x) => x.reduce((s, v, k) => s + v * b[k], 0));
          const w = eta.map((e) => Math.exp(e));
          let S0R = 0, S1R = new Array(p).fill(0), S2R = Array.from({ length: p }, () => new Array(p).fill(0));
          for (const i of R) {
            S0R += w[i];
            for (let a = 0; a < p; a++) {
              S1R[a] += w[i] * X[i][a];
              for (let c = 0; c < p; c++) S2R[a][c] += w[i] * X[i][a] * X[i][c];
            }
          }
          let S0D = 0, S1D = new Array(p).fill(0), S2D = Array.from({ length: p }, () => new Array(p).fill(0));
          for (const i of D) {
            S0D += w[i];
            for (let a = 0; a < p; a++) {
              S1D[a] += w[i] * X[i][a];
              for (let c = 0; c < p; c++) S2D[a][c] += w[i] * X[i][a] * X[i][c];
            }
          }
          for (const i of D) ll += eta[i];
          if (ties === "breslow") {
            // 式 (3.10)：d_j 个死亡视为同时，分母取风险集和的 d_j 次幂
            ll -= d * Math.log(S0R);
            for (let a = 0; a < p; a++) {
              const s1 = S1R[a] / S0R;
              grad[a] -= d * s1;
              for (let c = 0; c < p; c++) {
                hess[a][c] -= d * (S2R[a][c] / S0R - s1 * (S1R[c] / S0R));
              }
            }
          } else {
            for (let l = 0; l < d; l++) {
              const f = l / d;
              const s0 = S0R - f * S0D;
              ll -= Math.log(s0);
              for (let a = 0; a < p; a++) {
                const s1 = S1R[a] - f * S1D[a];
                grad[a] -= s1 / s0; // Σ_D x 在下面统一补上
                for (let c = 0; c < p; c++) {
                  const s2 = S2R[a][c] - f * S2D[a][c];
                  hess[a][c] -= s2 / s0 - (s1 / s0) * ((S1R[c] - f * S1D[c]) / s0);
                }
              }
            }
          }
            for (const i of D) for (let a = 0; a < p; a++) grad[a] += X[i][a];
          }
        }
      return { ll, grad, hess };
    }

    let ev = evaluate(beta);
    let iter = 0, converged = false;
    while (iter < 60) {
      const H = ev.hess;
      const g = ev.grad;
      const step = solve(H.map((r) => r.map((v) => -v)), g);
      let maxStep = 0;
      for (let a = 0; a < p; a++) maxStep = Math.max(maxStep, Math.abs(step[a]));
      if (!Number.isFinite(maxStep)) break;
      // 步长保护
      let lambda = 1;
      const oldLL = ev.ll;
      let nb = beta.map((b, a) => b + lambda * step[a]);
      let nev = evaluate(nb);
      let guard = 0;
      while (nev.ll < oldLL - 1e-8 && guard < 20) {
        lambda /= 2; guard++;
        nb = beta.map((b, a) => b + lambda * step[a]);
        nev = evaluate(nb);
      }
      beta = nb; ev = nev; iter++;
      if (maxStep < 1e-8) { converged = true; break; }
    }

    const cov = invert(ev.hess.map((r) => r.map((v) => -v)));
    const se = beta.map((_, a) => Math.sqrt(Math.max(cov[a][a], 0)));
    const z = beta.map((b, a) => b / se[a]);
    const waldP = z.map((v) => 2 * (1 - pnorm(Math.abs(v))));

    // 基线累积风险 (Breslow)
    const eta = X.map((x) => x.reduce((s, v, k) => s + v * beta[k], 0));
    const w = eta.map((e) => Math.exp(e));
    const baseH = [];
    let H = 0;
    for (const t of uniqT) {
      let d = 0, s0 = 0;
      for (let i = 0; i < n; i++) {
        if (time[i] >= t) s0 += w[i];
        if (time[i] === t && status[i] === 1) d++;
      }
      if (d > 0) { H += d / s0; baseH.push({ t, H }); }
    }

    // 空模型对数似然（与所用作 ties 方法一致）
    let ll0 = 0;
    for (const t of uniqT) {
      let d = 0, r = 0;
      for (let i = 0; i < n; i++) {
        if (time[i] >= t) r++;
        if (time[i] === t && status[i] === 1) d++;
      }
      if (d === 0) continue;
      if (ties === "breslow") ll0 += -d * Math.log(r);
      else for (let l = 0; l < d; l++) ll0 += -Math.log(r - l);
    }

    // Kalbfleisch–Prentice 基线（式 3.19–3.23）：逐事件时间解 ξ_j
    const baseKP = [];
    let S0 = 1;
    for (let j = 0; j < uniqT.length; j++) {
      const t = uniqT[j];
      const D = [], R = [];
      for (let i = 0; i < n; i++) {
        if (time[i] === t && status[i] === 1) D.push(i);
        if (time[i] >= t) R.push(i);
      }
      if (D.length === 0) continue;
      const sR = R.reduce((s, i) => s + w[i], 0);
      // f(ξ) = Σ_D w_l / (1 - ξ^{w_l}) - Σ_R w_l，在 (0,1) 上单调递增
      const f = (xi) => {
        let s = 0;
        for (const i of D) s += w[i] / (1 - Math.pow(xi, w[i]));
        return s - sR;
      };
      let lo = 1e-12, hi = 1 - 1e-12;
      if (D.length === 1 && Math.abs(w[D[0]] - 1) < 1e-12) {
        // 无并列且 w=1 时闭式解
        lo = hi = 1 - 1 / sR;
      } else {
        for (let it = 0; it < 120; it++) {
          const mid = (lo + hi) / 2;
          if (f(mid) < 0) lo = mid; else hi = mid;
        }
      }
      const xi = (lo + hi) / 2;
      S0 *= xi;
      const nxt = uniqT[j + 1];
      const zero = xi <= 1e-9;
      baseKP.push({
        t, xi,
        // q = 1−ξ：式 (3.19) 的“区间内死亡概率”，表 3.19 的 h 列
        q: 1 - xi,
        S: S0,
        H: zero ? null : -Math.log(S0),
        // 式 (3.21)：假定区间内风险恒定，换算成单位时间风险
        h: zero || nxt === undefined || nxt <= t ? null : (1 - xi) / (nxt - t),
      });
    }

    return {
      beta, se, z, p: waldP,
      hr: beta.map((b) => Math.exp(b)),
      lo: beta.map((b, a) => Math.exp(b - 1.96 * se[a])),
      hi: beta.map((b, a) => Math.exp(b + 1.96 * se[a])),
      ll: ev.ll, ll0, lr: 2 * (ev.ll - ll0),
      lrP: pchisqUpper(2 * (ev.ll - ll0), p),
      n, events: status.reduce((a, b) => a + b, 0),
      names: covNames, iter, converged, cov,
      baseH, baseKP,
      concordance: concordance(rows, covNames, beta),
      gonenHeller: gonenHeller(eta),
    };
  }

  /* ---------- lasso（式 3.15–3.16） ---------- */

  /**
   * 惩罚偏似然：logL(β)/n − λ Σ|β_j|（glmnet 约定；λ 的标度随软件而异）。
   * 协变量先标准化（均值 0、标准差 1），返回的 betasOrig 已换算回原尺度。
   */
  function lassoPath(rows, covNames, opts = {}) {
    const n = rows.length;
    const p = covNames.length;
    const ties = opts.ties === "breslow" ? "breslow" : "efron";
    const nlam = opts.nLambda || 40;
    const X0 = rows.map((r) => covNames.map((c) => Number(r[c])));
    const mu = [], sd = [];
    for (let a = 0; a < p; a++) {
      const col = X0.map((x) => x[a]);
      const m = col.reduce((s, v) => s + v, 0) / n;
      const s = Math.sqrt(col.reduce((s, v) => s + (v - m) * (v - m), 0) / (n - 1));
      mu.push(m); sd.push(s || 1);
    }
    const X = X0.map((x) => x.map((v, a) => (v - mu[a]) / sd[a]));
    const time = rows.map((r) => Number(r.time));
    const status = rows.map((r) => Number(r.status));
    const uniqT = [...new Set(time)].sort((a, b) => a - b);

    const sets = [];
    for (const t of uniqT) {
      const D = [], R = [];
      for (let i = 0; i < n; i++) {
        if (time[i] === t && status[i] === 1) D.push(i);
        if (time[i] >= t) R.push(i);
      }
      if (D.length) sets.push({ t, D, R, d: D.length });
    }

    // 返回对数偏似然、梯度、负 Hessian（均按 1/n 标度）
    function derivs(b) {
      let ll = 0;
      const grad = new Array(p).fill(0);
      const hess = Array.from({ length: p }, () => new Array(p).fill(0));
      const eta = X.map((x) => x.reduce((s, v, k) => s + v * b[k], 0));
      const w = eta.map((e) => Math.exp(e));
      for (const s of sets) {
        let S0 = 0, S1 = new Array(p).fill(0), S2 = Array.from({ length: p }, () => new Array(p).fill(0));
        for (const i of s.R) {
          S0 += w[i];
          for (let a = 0; a < p; a++) {
            S1[a] += w[i] * X[i][a];
            for (let c = 0; c < p; c++) S2[a][c] += w[i] * X[i][a] * X[i][c];
          }
        }
        for (const i of s.D) {
          ll += eta[i];
          for (let a = 0; a < p; a++) grad[a] += X[i][a];
        }
        if (ties === "breslow") {
          ll -= s.d * Math.log(S0);
          for (let a = 0; a < p; a++) {
            const s1 = S1[a] / S0;
            grad[a] -= s.d * s1;
            for (let c = 0; c < p; c++) {
              hess[a][c] -= s.d * (S2[a][c] / S0 - s1 * (S1[c] / S0));
            }
          }
        } else {
          let S0D = 0, S1D = new Array(p).fill(0), S2D = Array.from({ length: p }, () => new Array(p).fill(0));
          for (const i of s.D) {
            S0D += w[i];
            for (let a = 0; a < p; a++) {
              S1D[a] += w[i] * X[i][a];
              for (let c = 0; c < p; c++) S2D[a][c] += w[i] * X[i][a] * X[i][c];
            }
          }
          for (let l = 0; l < s.d; l++) {
            const f = l / s.d;
            const s0 = S0 - f * S0D;
            ll -= Math.log(s0);
            for (let a = 0; a < p; a++) {
              const s1 = S1[a] - f * S1D[a];
              grad[a] -= s1 / s0;
              for (let c = 0; c < p; c++) {
                const s2 = S2[a][c] - f * S2D[a][c];
                hess[a][c] -= s2 / s0 - (s1 / s0) * ((S1[c] - f * S1D[c]) / s0);
              }
            }
          }
        }
      }
      return { ll: ll / n, grad: grad.map((v) => v / n), hess: hess.map((r) => r.map((v) => -v / n)) };
    }

    // 只要目标值时的快速路径（线搜索用，不算梯度/Hessian）
    function lossOnly(b) {
      let ll = 0;
      const eta = X.map((x) => x.reduce((s, v, k) => s + v * b[k], 0));
      const w = eta.map((e) => Math.exp(e));
      for (const s of sets) {
        let S0 = 0, S0D = 0;
        for (const i of s.R) S0 += w[i];
        for (const i of s.D) ll += eta[i];
        if (ties === "breslow") ll -= s.d * Math.log(S0);
        else {
          for (const i of s.D) S0D += w[i];
          for (let l = 0; l < s.d; l++) ll -= Math.log(S0 - (l / s.d) * S0D);
        }
      }
      return ll / n;
    }

    const g0 = derivs(new Array(p).fill(0)).grad.map((v) => Math.abs(v));
    let lamMax = Math.max(...g0);
    if (!(lamMax > 0)) lamMax = 1;
    let lambdas;
    if (opts.lambdas) {
      lambdas = opts.lambdas.slice();
    } else {
      const lamMin = lamMax * (opts.lambdaMinRatio || 0.01);
      lambdas = [];
      for (let i = 0; i < nlam; i++) {
        lambdas.push(lamMax * Math.pow(lamMin / lamMax, i / (nlam - 1)));
      }
    }

    const soft = (v, k) => (v > k ? v - k : v < -k ? v + k : 0);
    const path = [];
    let b = new Array(p).fill(0);
    let step = 1;
    for (const lam of lambdas) {
      // 近端梯度（FISTA 加速），回溯线搜索保证充分下降
      let y = b.slice();
      let t = 1;
      for (let it = 0; it < 300; it++) {
        const { ll, grad } = derivs(y);
        let s = step, nb = null, ok = false;
        for (let bt = 0; bt < 40; bt++) {
          nb = y.map((v, a) => soft(v + s * grad[a], s * lam));
          let lin = ll, sq = 0;
          const nll = lossOnly(nb);
          for (let a = 0; a < p; a++) {
            lin += grad[a] * (nb[a] - y[a]);
            sq += (nb[a] - y[a]) * (nb[a] - y[a]);
          }
          if (nll >= lin - sq / (2 * s) - 1e-12) { ok = true; break; }
          s /= 2;
        }
        if (!ok) break;
        step = s * 1.2;
        const tNext = (1 + Math.sqrt(1 + 4 * t * t)) / 2;
        const mom = (t - 1) / tNext;
        const yNext = nb.map((v, a) => v + mom * (v - b[a]));
        const delta = Math.max(...nb.map((v, a) => Math.abs(v - b[a])));
        b = nb; y = yNext; t = tNext;
        if (delta < 1e-10) break;
      }
      path.push({
        lambda: lam,
        beta: b.slice(),
        betaOrig: b.map((v, a) => v / sd[a]),
        df: b.filter((v) => Math.abs(v) > 1e-8).length,
      });
    }

    // 偏似然（原始尺度），用于交叉验证
    function partialLL(betaOrig, idx) {
      const eta = idx.map((i) => X0[i].reduce((s, v, a) => s + v * betaOrig[a], 0));
      const w = eta.map((e) => Math.exp(e));
      let ll = 0;
      const ts = [...new Set(idx.map((i) => time[i]))].sort((a, b) => a - b);
      for (const t of ts) {
        const D = [], R = [];
        for (let k = 0; k < idx.length; k++) {
          const i = idx[k];
          if (time[i] === t && status[i] === 1) D.push(k);
          if (time[i] >= t) R.push(k);
        }
        if (!D.length) continue;
        let s0 = 0;
        for (const k of R) s0 += w[k];
        for (const k of D) ll += eta[k];
        if (ties === "breslow") ll -= D.length * Math.log(s0);
        else {
          let s0d = 0;
          for (const k of D) s0d += w[k];
          for (let l = 0; l < D.length; l++) ll -= Math.log(s0 - (l / D.length) * s0d);
        }
      }
      return ll;
    }

    // 交叉验证偏对数似然（式 3.17）：留一折，用其余折的路径预测该折
    let cv = null;
    if (opts.cv && opts.cv > 1) {
      const K = opts.cv;
      const foldOf = rows.map((_, i) => i % K);
      // 确定性打乱，避免生存时间有序时折间不平衡
      for (let i = n - 1; i > 0; i--) {
        const j = (i * 2654435761) % (i + 1);
        const tmp = foldOf[i]; foldOf[i] = foldOf[j]; foldOf[j] = tmp;
      }
      cv = new Array(lambdas.length).fill(0);
      for (let k = 0; k < K; k++) {
        const trIdx = [], teIdx = [];
        for (let i = 0; i < n; i++) (foldOf[i] === k ? teIdx : trIdx).push(i);
        const fit = lassoPath(trIdx.map((i) => rows[i]), covNames, {
          ties, lambdas, lambdaMinRatio: 1,
        });
        for (let li = 0; li < lambdas.length; li++) {
          cv[li] += partialLL(fit.path[li].betaOrig, teIdx);
        }
      }
    }

    return { lambdas, path, mu, sd, names: covNames, lambdaMax: lamMax, cv };
  }

  /* ---------- 时间依赖 ROC（式 3.40–3.46） ---------- */

  /**
   * KM 估计 S(t)。strict=true 时取 P(T>t)，否则取 P(T>=t)（事件时刻之前的值）。
   * rows 需含 time/status。
   */
  function kmAt(rows, t, strict = true) {
    const times = rows.map((r) => Number(r.time));
    const status = rows.map((r) => Number(r.status));
    const ev = [...new Set(times.filter((_, i) => status[i] === 1))].sort((a, b) => a - b);
    let S = 1;
    for (const u of ev) {
      if (strict ? u > t : u >= t) break;
      let n = 0, d = 0;
      for (let i = 0; i < times.length; i++) {
        if (times[i] >= u) n++;
        if (times[i] === u && status[i] === 1) d++;
      }
      S *= (n - d) / n;
    }
    return S;
  }

  /**
   * 时间依赖 ROC（Kaplan–Meier 版本，式 3.42–3.43）。
   * score: 与 rows 等长的风险评分数组；t: 评价时点。
   * 返回 { points:[{fpr,sens,c}], auc }。
   */
  function tdROC(rows, score, t, opts = {}) {
    const strict = opts.strict !== false;
    const n = rows.length;
    const Sall = kmAt(rows, t, strict);
    const uniq = [...new Set(score)].sort((a, b) => a - b);
    const pts = [];
    for (const c of uniq) {
      const hi = [], lo = [];
      for (let i = 0; i < n; i++) (score[i] > c ? hi : lo).push(rows[i]);
      if (!hi.length || !lo.length) continue;
      const p = lo.length / n;
      const sens = ((1 - kmAt(hi, t, strict)) * (1 - p)) / (1 - Sall);
      const spec = (kmAt(lo, t, strict) * p) / Sall;
      pts.push({ fpr: 1 - spec, sens, c });
    }
    pts.sort((a, b) => a.fpr - b.fpr);
    let auc = 0;
    for (let i = 1; i < pts.length; i++) {
      auc += ((pts[i].fpr - pts[i - 1].fpr) * (pts[i].sens + pts[i - 1].sens)) / 2;
    }
    return { points: pts, auc, Sall };
  }

  /**
   * 最近邻平滑加权 KM 的时间依赖 ROC（式 3.44–3.46），ω 默认 0.05。
   * 权重 K_ω(x_i,x_j)：当 |p̂_X(x_i) − p̂_X(x_j)| ≤ ω 时取 1，否则 0。
   */
  function tdROCNN(rows, score, t, opts = {}) {
    const omega = opts.omega || 0.05;
    const n = rows.length;
    const time = rows.map((r) => Number(r.time));
    const status = rows.map((r) => Number(r.status));
    // p̂_X(x_i)：小于等于 x_i 的观测比例
    const phat = score.map((v) => score.filter((u) => u <= v).length / n);
    const uniqT = [...new Set(time.filter((_, i) => status[i] === 1))].sort((a, b) => a - b);

    // 第 i 个个体的平滑条件生存函数，在事件时间上取值
    const surv = score.map((_, i) => {
      const wt = score.map((_, j) => (Math.abs(phat[i] - phat[j]) <= omega ? 1 : 0));
      const out = [];
      let S = 1;
      for (const s of uniqT) {
        if (s > t) break;
        let num = 0, den = 0;
        for (let j = 0; j < n; j++) {
          if (!wt[j]) continue;
          if (time[j] === s && status[j] === 1) num += 1;
          if (time[j] >= s) den += 1;
        }
        if (den > 0) S *= 1 - num / den;
        out.push({ t: s, S });
      }
      return S;
    });

    const uniq = [...new Set(score)].sort((a, b) => a - b);
    const pts = [];
    const Sinf = surv.reduce((a, b) => a + b, 0) / n; // Ŝ_ω(t, −∞)
    for (const c of uniq) {
      const pc = score.filter((v) => v <= c).length / n;
      let Stc = 0;
      for (let i = 0; i < n; i++) if (score[i] > c) Stc += surv[i];
      Stc /= n;
      const sens = (1 - pc - Stc) / (1 - Sinf);
      const spec = 1 - Stc / Sinf;
      pts.push({ fpr: 1 - spec, sens, c });
    }
    pts.sort((a, b) => a.fpr - b.fpr);
    let auc = 0;
    for (let i = 1; i < pts.length; i++) {
      auc += ((pts[i].fpr - pts[i - 1].fpr) * (pts[i].sens + pts[i - 1].sens)) / 2;
    }
    return { points: pts, auc, Sall: Sinf };
  }

  /** Gönen–Heller 一致性概率 K（式 3.12.1） */
  function gonenHeller(eta) {
    const n = eta.length;
    let s = 0;
    for (let i = 0; i < n; i++) {
      for (let j = i + 1; j < n; j++) {
        const d = eta[j] - eta[i];
        if (d < 0) s += 1 / (1 + Math.exp(d));
        if (-d < 0) s += 1 / (1 + Math.exp(-d));
      }
    }
    return (2 / (n * (n - 1))) * s;
  }

  function concordance(rows, covNames, beta) {
    let conc = 0, discord = 0, tied = 0;
    const n = rows.length;
    const lp = rows.map((r) => covNames.reduce((s, c) => s + Number(r[c]) * beta[covNames.indexOf(c)], 0));
    for (let i = 0; i < n; i++) {
      for (let j = i + 1; j < n; j++) {
        const ti = Number(rows[i].time), tj = Number(rows[j].time);
        const si = Number(rows[i].status), sj = Number(rows[j].status);
        if (ti === tj) continue;
        const [a, b] = ti < tj ? [i, j] : [j, i];
        if (Number(rows[a].status) !== 1) continue; // 较早者需为事件
        if (lp[a] === lp[b]) { tied++; continue; }
        if (lp[a] > lp[b]) conc++; else discord++;
      }
    }
    return { c: (conc + 0.5 * tied) / (conc + discord + tied), conc, discord, tied };
  }

  function solve(A, b) {
    const n = b.length;
    const M = A.map((r, i) => [...r, b[i]]);
    for (let col = 0; col < n; col++) {
      let piv = col;
      for (let r = col + 1; r < n; r++) if (Math.abs(M[r][col]) > Math.abs(M[piv][col])) piv = r;
      [M[col], M[piv]] = [M[piv], M[col]];
      if (Math.abs(M[col][col]) < 1e-12) return new Array(n).fill(NaN);
      for (let r = 0; r < n; r++) {
        if (r === col) continue;
        const f = M[r][col] / M[col][col];
        for (let c = col; c <= n; c++) M[r][c] -= f * M[col][c];
      }
    }
    return M.map((row, i) => row[n] / row[i]);
  }

  function invert(A) {
    const n = A.length;
    const M = A.map((r, i) => [...r, ...Array.from({ length: n }, (_, j) => (i === j ? 1 : 0))]);
    for (let col = 0; col < n; col++) {
      let piv = col;
      for (let r = col + 1; r < n; r++) if (Math.abs(M[r][col]) > Math.abs(M[piv][col])) piv = r;
      [M[col], M[piv]] = [M[piv], M[col]];
      const d = M[col][col];
      if (Math.abs(d) < 1e-14) return A.map((r) => r.map(() => NaN));
      for (let c = 0; c < 2 * n; c++) M[col][c] /= d;
      for (let r = 0; r < n; r++) {
        if (r === col) continue;
        const f = M[r][col];
        for (let c = 0; c < 2 * n; c++) M[r][c] -= f * M[col][c];
      }
    }
    return M.map((r) => r.slice(n));
  }

  /* ---------- 参数分布 ---------- */

  const dist = {
    exponential: {
      label: "指数",
      h: (t, lam) => lam,
      H: (t, lam) => lam * t,
      S: (t, lam) => Math.exp(-lam * t),
      median: (lam) => Math.log(2) / lam,
      params: ["λ"],
    },
    weibull: {
      label: "Weibull",
      h: (t, lam, g) => lam * g * Math.pow(t, g - 1),
      H: (t, lam, g) => lam * Math.pow(t, g),
      S: (t, lam, g) => Math.exp(-lam * Math.pow(t, g)),
      median: (lam, g) => Math.pow(Math.log(2) / lam, 1 / g),
      params: ["λ", "γ"],
    },
    loglogistic: {
      label: "对数逻辑",
      h: (t, th, k) => (Math.exp(th) * k * Math.pow(t, k - 1)) / (1 + Math.exp(th) * Math.pow(t, k)),
      H: (t, th, k) => Math.log(1 + Math.exp(th) * Math.pow(t, k)),
      S: (t, th, k) => 1 / (1 + Math.exp(th) * Math.pow(t, k)),
      median: (th, k) => Math.exp(-th / k),
      params: ["θ", "κ"],
    },
    gompertz: {
      label: "Gompertz",
      h: (t, a, b) => a * Math.exp(b * t),
      H: (t, a, b) => (a / b) * (Math.exp(b * t) - 1),
      S: (t, a, b) => Math.exp(-(a / b) * (Math.exp(b * t) - 1)),
      median: (a, b) => Math.log(1 + (b * Math.log(2)) / a) / b,
      params: ["a", "b"],
    },
    lognormal: {
      label: "对数正态",
      h: (t, mu, sig) => {
        const z = (Math.log(t) - mu) / sig;
        const phi = Math.exp(-0.5 * z * z) / Math.sqrt(2 * Math.PI);
        return phi / (sig * t * (1 - pnorm(z)));
      },
      H: (t, mu, sig) => -Math.log(1 - pnorm((Math.log(t) - mu) / sig)),
      S: (t, mu, sig) => 1 - pnorm((Math.log(t) - mu) / sig),
      median: (mu) => Math.exp(mu),
      params: ["μ", "σ"],
    },
  };

  // Nelder–Mead。参数少（≤ 8），目标函数光滑，单纯形法比数值 Newton 稳；
  // 远离最优时数值 Hessian 可能不正定，Newton 步会直接失败。
  function nelderMead(f, x0, opts2 = {}) {
    const maxit = opts2.maxit || 4000;
    const tol = opts2.tol || 1e-11;
    const kk = x0.length;
    const scale = opts2.scale || x0.map((v) => 0.2 * (1 + Math.abs(v)));
    let simplex = [x0.slice()];
    for (let i = 0; i < kk; i++) {
      const p = x0.slice();
      p[i] += scale[i];
      simplex.push(p);
    }
    let vals = simplex.map(f);
    for (let it = 0; it < maxit; it++) {
      const ord = vals.map((v, i) => i).sort((a, b) => vals[a] - vals[b]);
      simplex = ord.map((i) => simplex[i]);
      vals = ord.map((i) => vals[i]);
      if (Math.abs(vals[kk] - vals[0]) < tol) break;
      const cen = new Array(kk).fill(0);
      for (let i = 0; i < kk; i++) for (let j = 0; j < kk; j++) cen[j] += simplex[i][j] / kk;
      const worst = simplex[kk];
      const refl = cen.map((c, j) => c + (c - worst[j]));
      const fr = f(refl);
      if (fr < vals[0]) {
        const exp = cen.map((c, j) => c + 2 * (c - worst[j]));
        const fe = f(exp);
        if (fe < fr) { simplex[kk] = exp; vals[kk] = fe; }
        else { simplex[kk] = refl; vals[kk] = fr; }
      } else if (fr < vals[kk - 1]) {
        simplex[kk] = refl; vals[kk] = fr;
      } else {
        const con = cen.map((c, j) => c + 0.5 * (worst[j] - c));
        const fc = f(con);
        if (fc < vals[kk]) { simplex[kk] = con; vals[kk] = fc; }
        else {
          for (let i = 1; i <= kk; i++) {
            simplex[i] = simplex[i].map((v, j) => simplex[0][j] + 0.5 * (v - simplex[0][j]));
            vals[i] = f(simplex[i]);
          }
        }
      }
    }
    const ord = vals.map((v, i) => i).sort((a, b) => vals[a] - vals[b]);
    return { x: simplex[ord[0]], value: vals[ord[0]] };
  }

  /* ---------- 参数回归模型（第 5 章） ---------- */

  // 对数线性 AFT 模型的误差分布：log T = mu + alpha'x + sigma * eps
  // f_eps / S_eps 用于构造似然；z = (log t - mu - alpha'x)/sigma
  const aftErr = {
    weibull: {
      label: "Weibull",
      logf: (z) => z - Math.exp(z),              // Gumbel（极值）分布
      logS: (z) => -Math.exp(z),
      varEps: Math.PI * Math.PI / 6,
    },
    loglogistic: {
      label: "对数逻辑",
      logf: (z) => z - 2 * Math.log1p(Math.exp(z)),
      logS: (z) => -Math.log1p(Math.exp(z)),
      varEps: Math.PI * Math.PI / 3,
    },
    lognormal: {
      label: "对数正态",
      logf: (z) => -0.5 * z * z - 0.5 * Math.log(2 * Math.PI),
      logS: (z) => Math.log(Math.max(1e-300, 1 - pnorm(z))),
      varEps: 1,
    },
    exponential: {
      label: "指数",
      logf: (z) => z - Math.exp(z),              // 等价于 Weibull 且 sigma = 1
      logS: (z) => -Math.exp(z),
      varEps: Math.PI * Math.PI / 6,
    },
  };

  /**
   * 拟合参数 AFT 模型（对数线性形式，式 5.61）。
   * rows: [{time, status, ...}]；covNames 是解释变量名。
   * opts.dist: weibull | loglogistic | lognormal | exponential
   * opts.fixedScale: 指数模型把 sigma 固定为 1
   * 返回 { dist, names, coef（mu, alpha...）, scale, vcov, loglik, n, ... }
   */
  function aftFit(rows, covNames, opts = {}) {
    const distName = opts.dist || "weibull";
    const err = aftErr[distName];
    if (!err) throw new Error("unknown AFT distribution: " + distName);
    const fixedScale = distName === "exponential";
    const p = covNames.length;
    const k = fixedScale ? p + 1 : p + 2;   // mu, alpha(p), [log sigma]
    const n = rows.length;
    const time = rows.map((r) => Number(r.time));
    const status = rows.map((r) => Number(r.status));
    const X = rows.map((r) => covNames.map((c) => Number(r[c])));

    // 参数向量：theta = [mu, alpha_1..alpha_p, log sigma]
    function unpack(th) {
      const mu = th[0];
      const al = th.slice(1, 1 + p);
      const sig = fixedScale ? 1 : Math.exp(th[k - 1]);
      return { mu, al, sig };
    }

    function loglik(th) {
      const { mu, al, sig } = unpack(th);
      let ll = 0;
      for (let i = 0; i < n; i++) {
        let eta = mu;
        for (let j = 0; j < p; j++) eta += al[j] * X[i][j];
        const z = (Math.log(time[i]) - eta) / sig;
        ll += status[i] * (err.logf(z) - Math.log(sig) - Math.log(time[i]))
            + (1 - status[i]) * err.logS(z);
      }
      return ll;
    }

    // 数值梯度与 Hessian（中心差分）；参数少，够用且不依赖分布细节
    function grad(th) {
      const g = new Array(k).fill(0);
      for (let j = 0; j < k; j++) {
        const h = 1e-5 * (1 + Math.abs(th[j]));
        const a = th.slice(), b = th.slice();
        a[j] += h; b[j] -= h;
        g[j] = (loglik(a) - loglik(b)) / (2 * h);
      }
      return g;
    }
    function hess(th) {
      const H = Array.from({ length: k }, () => new Array(k).fill(0));
      for (let j = 0; j < k; j++) {
        const hj = 1e-4 * (1 + Math.abs(th[j]));
        for (let l = j; l < k; l++) {
          const hl = 1e-4 * (1 + Math.abs(th[l]));
          const a = th.slice(), b = th.slice(), c = th.slice(), d = th.slice();
          a[j] += hj; a[l] += hl;
          b[j] += hj; b[l] -= hl;
          c[j] -= hj; c[l] += hl;
          d[j] -= hj; d[l] -= hl;
          const v = (loglik(a) - loglik(b) - loglik(c) + loglik(d)) / (4 * hj * hl);
          H[j][l] = v; H[l][j] = v;
        }
      }
      return H;
    }

    // 初值：最小二乘拟合 log t（删失观测按事件处理），sigma 取残差标准差
    let th = new Array(k).fill(0);
    {
      const y = time.map((t) => Math.log(t));
      const A = [new Array(p + 1).fill(1)];
      // 正规方程
      const M = Array.from({ length: p + 1 }, () => new Array(p + 1).fill(0));
      const rhs = new Array(p + 1).fill(0);
      for (let i = 0; i < n; i++) {
        const row = [1].concat(X[i]);
        for (let a = 0; a <= p; a++) {
          rhs[a] += row[a] * y[i];
          for (let b = 0; b <= p; b++) M[a][b] += row[a] * row[b];
        }
      }
      const beta0 = solve(M, rhs);
      for (let a = 0; a <= p; a++) th[a] = beta0[a] || 0;
      let ss = 0;
      for (let i = 0; i < n; i++) {
        let fit = th[0];
        for (let j = 0; j < p; j++) fit += th[j + 1] * X[i][j];
        ss += (y[i] - fit) * (y[i] - fit);
      }
      const s0 = Math.sqrt(ss / Math.max(1, n - p - 1));
      if (!fixedScale) th[k - 1] = Math.log(Math.max(0.05, s0));
      void A;
    }

    let nm = nelderMead((p) => -loglik(p), th, { scale: th.map((v) => 0.3 * (1 + Math.abs(v))) });
    // 再从最优点重启一次，确保收敛到极小值而不是单纯形塌缩
    nm = nelderMead((p) => -loglik(p), nm.x, { scale: nm.x.map((v) => 0.02 * (1 + Math.abs(v))) });
    th = nm.x;
    const ll = -nm.value;

    const H = hess(th);
    const vcov = invert(H.map((r) => r.map((v) => -v)));
    const { mu, al, sig } = unpack(th);
    const se = vcov.map((r, i) => Math.sqrt(Math.max(0, r[i])));

    // Weibull 的 PH 参数（式 5.53 的反向）：lambda = exp(-mu/sigma)，gamma = 1/sigma
    const betaPH = al.map((a) => -a / sig);

    return {
      dist: distName, names: covNames, n,
      mu, alpha: al, sigma: sig, theta: th,
      seMu: se[0], seAlpha: se.slice(1, 1 + p), seLogSigma: fixedScale ? 0 : se[k - 1],
      vcov, loglik: ll, fixedScale,
      betaPH, gamma: 1 / sig, lambda: Math.exp(-mu / sig),
      varEps: err.varEps,
    };
  }

  /** AFT 模型的线性预测 mu + alpha'x（未取指数） */
  function aftLinear(fit, x) {
    let v = fit.mu;
    for (let j = 0; j < fit.alpha.length; j++) v += fit.alpha[j] * Number(x[fit.names[j]] || 0);
    return v;
  }

  /** AFT 模型的第 p 百分位数（式 5.69 / 5.70 / 5.73 的统一写法） */
  function aftPercentile(fit, x, pct) {
    const eta = aftLinear(fit, x);
    const u = pct / 100;
    let q;
    switch (fit.dist) {
      case "weibull":
      case "exponential":
        q = Math.log(-Math.log(1 - u));         // Gumbel 分位数
        break;
      case "loglogistic":
        q = Math.log(u / (1 - u));              // logistic 分位数
        break;
      default:
        q = qnorm(u);                           // 正态分位数
    }
    return Math.exp(fit.sigma * q + eta);
  }

  /** 参数模型的生存函数：S_i(t) = S_eps((log t - eta)/sigma) */
  function aftSurv(fit, x, t) {
    const eta = aftLinear(fit, x);
    const z = (Math.log(t) - eta) / fit.sigma;
    return Math.exp(aftErr[fit.dist].logS(z));
  }

  /**
   * 参数比例风险模型（式 5.41 / 5.42，以及 5.8 节的 Gompertz 版本）。
   *   dist = "weibull" : h_i(t) = exp(beta'x) λ γ t^(γ-1)
   *   dist = "gompertz": h_i(t) = exp(beta'x) λ exp(θ t)
   * 直接在 PH 参数化下最大化似然，β 与其标准误就是输出里要报告的东西。
   */
  function phParamFit(rows, covNames, opts = {}) {
    const distName = opts.dist || "weibull";
    const p = covNames.length;
    const n = rows.length;
    const time = rows.map((r) => Number(r.time));
    const status = rows.map((r) => Number(r.status));
    const X = rows.map((r) => covNames.map((c) => Number(r[c])));
    // theta = [beta_1..beta_p, log lambda, log gamma] 或 [beta, log lambda, theta]
    const k = p + 2;

    function unpack(th) {
      const beta = th.slice(0, p);
      const lam = Math.exp(th[p]);
      if (distName === "gompertz") return { beta, lam, theta: th[p + 1], gamma: 1 };
      return { beta, lam, gamma: Math.exp(th[p + 1]) };
    }

    function loglik(th) {
      const { beta, lam, gamma, theta } = unpack(th);
      let ll = 0;
      for (let i = 0; i < n; i++) {
        let eta = 0;
        for (let j = 0; j < p; j++) eta += beta[j] * X[i][j];
        const t = time[i];
        let logh, H;
        if (distName === "gompertz") {
          logh = eta + Math.log(lam) + theta * t;
          H = Math.exp(eta) * (lam / theta) * (Math.exp(theta * t) - 1);
        } else {
          logh = eta + Math.log(lam) + Math.log(gamma) + (gamma - 1) * Math.log(t);
          H = Math.exp(eta) * lam * Math.pow(t, gamma);
        }
        ll += status[i] * logh - H;
      }
      return ll;
    }

    function hess(th) {
      const H = Array.from({ length: k }, () => new Array(k).fill(0));
      for (let j = 0; j < k; j++) {
        const hj = 1e-4 * (1 + Math.abs(th[j]));
        for (let l = j; l < k; l++) {
          const hl = 1e-4 * (1 + Math.abs(th[l]));
          const a = th.slice(), b = th.slice(), c = th.slice(), d = th.slice();
          a[j] += hj; a[l] += hl;
          b[j] += hj; b[l] -= hl;
          c[j] -= hj; c[l] += hl;
          d[j] -= hj; d[l] -= hl;
          const v = (loglik(a) - loglik(b) - loglik(c) + loglik(d)) / (4 * hj * hl);
          H[j][l] = v; H[l][j] = v;
        }
      }
      return H;
    }

    // 初值：由 AFT 拟合换算（Weibull），Gompertz 用常数风险起步
    let th = new Array(k).fill(0);
    if (distName === "weibull") {
      const af = aftFit(rows, covNames, { dist: "weibull" });
      for (let j = 0; j < p; j++) th[j] = af.betaPH[j];
      th[p] = Math.log(af.lambda);
      th[p + 1] = Math.log(af.gamma);
    } else {
      const af = aftFit(rows, covNames, { dist: "weibull" });
      for (let j = 0; j < p; j++) th[j] = af.betaPH[j];
      th[p] = Math.log(af.lambda);
      th[p + 1] = 1e-4;
    }

    const nm = nelderMead((q) => -loglik(q), th,
      { scale: th.map((v, i) => (i < p ? 0.1 : 0.3)) });
    th = nm.x;
    const ll = -nm.value;
    const vcov = invert(hess(th).map((r) => r.map((v) => -v)));
    const { beta, lam, gamma, theta } = unpack(th);
    return {
      dist: distName, names: covNames, n, beta, lambda: lam, gamma, theta,
      se: beta.map((_, j) => Math.sqrt(Math.max(0, vcov[j][j]))),
      seLogLambda: Math.sqrt(Math.max(0, vcov[p][p])),
      seShape: Math.sqrt(Math.max(0, vcov[p + 1][p + 1])),
      vcov, loglik: ll, p,
    };
  }

  /* ---------- 限制平均生存时间 ---------- */

  function rmst(kmRes, tau) {
    let area = 0, prevT = 0, prevS = 1;
    for (const s of kmRes.steps) {
      if (s.t > tau) break;
      area += prevS * (s.t - prevT);
      prevT = s.t; prevS = s.S;
    }
    if (prevT < tau) area += prevS * (tau - prevT);
    return area;
  }

  /* ---------- 累积发病率（竞争风险, Aalen–Johansen） ---------- */

  function cumInc(times, status, cause) {
    // status: 0 删失, 1..K 事件类型; cause 指定关注的类型
    const uniq = [...new Set(times)].sort((a, b) => a - b);
    let atRisk = times.length, surv = 1;
    const steps = [{ t: 0, cif: 0, surv: 1 }];
    for (const t of uniq) {
      let dAll = 0, dC = 0, c = 0;
      for (let i = 0; i < times.length; i++) {
        if (times[i] !== t) continue;
        if (status[i] === 0) c++;
        else { dAll++; if (status[i] === cause) dC++; }
      }
      if (dAll > 0) {
        const cifPrev = steps[steps.length - 1].cif;
        const cif = cifPrev + surv * (dC / atRisk);
        surv *= 1 - dAll / atRisk;
        steps.push({ t, cif, surv, dAll, dC });
      }
      atRisk -= dAll + c;
    }
    return { steps };
  }

  /* ============================================================
     轻量 SVG 图表
     ============================================================ */

  const NS = "http://www.w3.org/2000/svg";

  function el(tag, attrs = {}, parent) {
    const e = document.createElementNS(NS, tag);
    for (const k in attrs) {
      if (k === "text") e.textContent = attrs[k];
      else e.setAttribute(k, attrs[k]);
    }
    if (parent) parent.appendChild(e);
    return e;
  }

  class Chart {
    constructor(host, opts = {}) {
      this.host = host;
      this.opts = Object.assign({
        height: 300, margin: { top: 16, right: 20, bottom: 44, left: 56 },
        xLabel: "", yLabel: "", xType: "linear",
        yDomain: null, xDomain: null, yTicks: 5, xTicks: 6,
        yFormat: (v) => fmt(v, v >= 10 ? 0 : 2),
        xFormat: (v) => fmt(v, v >= 10 ? 0 : 1),
      }, opts);
      host.innerHTML = "";
      this.wrap = document.createElement("div");
      this.wrap.className = "chart";
      host.appendChild(this.wrap);
      this.svg = el("svg", { viewBox: "0 0 800 " + this.opts.height, preserveAspectRatio: "xMidYMid meet" }, this.wrap);
      this.W = 800;
      this.H = this.opts.height;
      this.m = this.opts.margin;
      this.tip = document.createElement("div");
      this.tip.className = "tooltip";
      this.wrap.appendChild(this.tip);
    }

    setScales(dataX, dataY) {
      const o = this.opts;
      let x0 = o.xDomain ? o.xDomain[0] : Math.min(...dataX);
      let x1 = o.xDomain ? o.xDomain[1] : Math.max(...dataX);
      if (!o.xDomain) { x0 = Math.min(0, x0); }
      if (x0 === x1) x1 = x0 + 1;
      let y0 = o.yDomain ? o.yDomain[0] : Math.min(...dataY);
      let y1 = o.yDomain ? o.yDomain[1] : Math.max(...dataY);
      if (!o.yDomain) { y1 = y1 + (y1 - y0) * 0.06; }
      if (y0 === y1) y1 = y0 + 1;
      this.x0 = x0; this.x1 = x1; this.y0 = y0; this.y1 = y1;
      this.x = (v) => this.m.left + ((v - x0) / (x1 - x0)) * (this.W - this.m.left - this.m.right);
      this.y = (v) => this.H - this.m.bottom - ((v - y0) / (y1 - y0)) * (this.H - this.m.top - this.m.bottom);
      this.xInv = (px) => x0 + ((px - this.m.left) / (this.W - this.m.left - this.m.right)) * (x1 - x0);
      return this;
    }

    axes() {
      const o = this.opts;
      const g = el("g", {}, this.svg);
      // y grid + ticks
      const yTicks = o.yTickValues || niceTicks(this.y0, this.y1, o.yTicks);
      for (const v of yTicks) {
        el("line", { class: "grid-line", x1: this.m.left, x2: this.W - this.m.right, y1: this.y(v), y2: this.y(v) }, g);
        el("text", { x: this.m.left - 9, y: this.y(v) + 4, "text-anchor": "end", text: o.yFormat(v) }, g);
      }
      const xTicks = o.xTickValues || niceTicks(this.x0, this.x1, o.xTicks);
      for (const v of xTicks) {
        el("text", { x: this.x(v), y: this.H - this.m.bottom + 19, "text-anchor": "middle", text: o.xFormat(v) }, g);
      }
      el("line", { class: "axis-line", x1: this.m.left, x2: this.W - this.m.right, y1: this.H - this.m.bottom, y2: this.H - this.m.bottom }, g);
      el("line", { class: "axis-line", x1: this.m.left, x2: this.m.left, y1: this.m.top, y2: this.H - this.m.bottom }, g);
      if (o.xLabel) el("text", { class: "axis-title", x: (this.m.left + this.W - this.m.right) / 2, y: this.H - 8, "text-anchor": "middle", text: o.xLabel }, g);
      if (o.yLabel) {
        const t = el("text", { class: "axis-title", x: 0, y: 0, "text-anchor": "middle", text: o.yLabel }, g);
        t.setAttribute("transform", `translate(15,${(this.m.top + this.H - this.m.bottom) / 2}) rotate(-90)`);
      }
      this.plotG = el("g", {}, this.svg);
      return this;
    }

    /** 阶梯函数（KM 风格：先水平后垂直） */
    step(points, { color = "var(--series-1)", width = 2, dash = null, opacity = 1 } = {}) {
      if (!points.length) return this;
      let d = `M ${this.x(points[0][0])} ${this.y(points[0][1])}`;
      for (let i = 1; i < points.length; i++) {
        const [px, py] = points[i];
        d += ` H ${this.x(px)} V ${this.y(py)}`;
      }
      el("path", {
        d, fill: "none", stroke: color, "stroke-width": width,
        "stroke-linejoin": "round", "stroke-linecap": "round",
        "stroke-dasharray": dash || "none", opacity,
      }, this.plotG);
      return this;
    }

    /** 折线 */
    line(points, { color = "var(--series-1)", width = 2, dash = null, opacity = 1 } = {}) {
      if (!points.length) return this;
      const d = points.map((p, i) => `${i ? "L" : "M"} ${this.x(p[0])} ${this.y(p[1])}`).join(" ");
      el("path", {
        d, fill: "none", stroke: color, "stroke-width": width,
        "stroke-linejoin": "round", "stroke-linecap": "round",
        "stroke-dasharray": dash || "none", opacity,
      }, this.plotG);
      return this;
    }

    area(points, { color = "var(--series-1)", opacity = 0.1, baseline = null } = {}) {
      if (!points.length) return this;
      const b = baseline === null ? this.y0 : baseline;
      let d = `M ${this.x(points[0][0])} ${this.y(b)}`;
      for (const p of points) d += ` L ${this.x(p[0])} ${this.y(p[1])}`;
      d += ` L ${this.x(points[points.length - 1][0])} ${this.y(b)} Z`;
      el("path", { d, fill: color, opacity, stroke: "none" }, this.plotG);
      return this;
    }

    /** 带状区域（置信区间） */
    band(upper, lower, { color = "var(--series-1)", opacity = 0.14 } = {}) {
      if (!upper.length) return this;
      let d = `M ${this.x(upper[0][0])} ${this.y(upper[0][1])}`;
      for (const p of upper) d += ` L ${this.x(p[0])} ${this.y(p[1])}`;
      for (let i = lower.length - 1; i >= 0; i--) d += ` L ${this.x(lower[i][0])} ${this.y(lower[i][1])}`;
      d += " Z";
      el("path", { d, fill: color, opacity, stroke: "none" }, this.plotG);
      return this;
    }

    dots(points, { color = "var(--series-1)", r = 4.5, ring = true } = {}) {
      for (const p of points) {
        if (ring) el("circle", { cx: this.x(p[0]), cy: this.y(p[1]), r: r + 2, fill: "var(--surface-1)" }, this.plotG);
        el("circle", { cx: this.x(p[0]), cy: this.y(p[1]), r, fill: color }, this.plotG);
      }
      return this;
    }

    /** 删失标记：竖线 */
    censor(points, { color = "var(--series-1)", h = 6 } = {}) {
      for (const p of points) {
        const px = this.x(p[0]), py = this.y(p[1]);
        el("line", { x1: px, x2: px, y1: py - h, y2: py + h, stroke: color, "stroke-width": 1.6 }, this.plotG);
      }
      return this;
    }

    label(x, y, text, { color = "var(--ink-2)", anchor = "start", dx = 0, dy = 0 } = {}) {
      el("text", { class: "data-label", x: this.x(x) + dx, y: this.y(y) + dy, "text-anchor": anchor, text, fill: color }, this.plotG);
      return this;
    }

    /** 横向参考线 */
    hline(y, { color = "var(--line-strong)", dash = "4 4", label = null } = {}) {
      el("line", { x1: this.m.left, x2: this.W - this.m.right, y1: this.y(y), y2: this.y(y), stroke: color, "stroke-width": 1, "stroke-dasharray": dash }, this.plotG);
      if (label) el("text", { x: this.W - this.m.right - 4, y: this.y(y) - 6, "text-anchor": "end", text: label, class: "data-label" }, this.plotG);
      return this;
    }

    vline(x, { color = "var(--line-strong)", dash = "4 4", label = null } = {}) {
      el("line", { x1: this.x(x), x2: this.x(x), y1: this.m.top, y2: this.H - this.m.bottom, stroke: color, "stroke-width": 1, "stroke-dasharray": dash }, this.plotG);
      if (label) el("text", { x: this.x(x) + 5, y: this.m.top + 12, text: label, class: "data-label" }, this.plotG);
      return this;
    }

    /** 矩形（柱状图、热图单元格） */
    rect(x, y, w, h, { color = "var(--series-1)", opacity = 1, radius = 0 } = {}) {
      const x0 = this.x(x), y0 = this.y(y + h);
      const ww = Math.max(0, this.x(x + w) - x0), hh = Math.max(0, this.y(y) - y0);
      el("rect", {
        x: x0, y: y0, width: ww, height: hh, rx: radius,
        fill: color, opacity, stroke: "none",
      }, this.plotG);
      return this;
    }

    /** 横向误差线：在 y 处画 lo–hi 区间，并在 est 处画方块 */
    errorBar(est, lo, hi, y, { color = "var(--series-1)", width = 2, cap = 5, size = 5 } = {}) {
      el("line", {
        x1: this.x(lo), x2: this.x(hi), y1: this.y(y), y2: this.y(y),
        stroke: color, "stroke-width": width,
      }, this.plotG);
      el("line", { x1: this.x(lo), x2: this.x(lo), y1: this.y(y) - cap, y2: this.y(y) + cap, stroke: color, "stroke-width": width }, this.plotG);
      el("line", { x1: this.x(hi), x2: this.x(hi), y1: this.y(y) - cap, y2: this.y(y) + cap, stroke: color, "stroke-width": width }, this.plotG);
      el("rect", {
        x: this.x(est) - size, y: this.y(y) - size, width: size * 2, height: size * 2,
        fill: color, rx: 1.5,
      }, this.plotG);
      return this;
    }

    /** 悬停层：callback 返回 HTML */
    hover(points, cb, { snap = true } = {}) {
      const rect = el("rect", {
        x: this.m.left, y: this.m.top,
        width: this.W - this.m.left - this.m.right,
        height: this.H - this.m.top - this.m.bottom,
        fill: "transparent", style: "cursor:crosshair",
      }, this.svg);
      const marker = el("line", {
        x1: 0, x2: 0, y1: this.m.top, y2: this.H - this.m.bottom,
        stroke: "var(--line-strong)", "stroke-width": 1, "stroke-dasharray": "3 3", opacity: 0,
      }, this.svg);
      rect.addEventListener("mousemove", (ev) => {
        const bb = this.svg.getBoundingClientRect();
        const px = ((ev.clientX - bb.left) / bb.width) * this.W;
        const xv = this.xInv(px);
        let best = points[0], bd = Infinity;
        for (const p of points) {
          const d = Math.abs(p[0] - xv);
          if (d < bd) { bd = d; best = p; }
        }
        const html = cb(best, xv);
        if (html === null) { this.tip.classList.remove("show"); marker.setAttribute("opacity", 0); return; }
        this.tip.innerHTML = html;
        this.tip.classList.add("show");
        const wrapBB = this.wrap.getBoundingClientRect();
        let left = (this.x(best[0]) / this.W) * wrapBB.width + 12;
        const top = (this.y(best[1]) / this.H) * wrapBB.height - 10;
        if (left + this.tip.offsetWidth > wrapBB.width) left = left - this.tip.offsetWidth - 24;
        this.tip.style.left = Math.max(0, left) + "px";
        this.tip.style.top = Math.max(0, top) + "px";
        marker.setAttribute("x1", this.x(best[0]));
        marker.setAttribute("x2", this.x(best[0]));
        marker.setAttribute("opacity", 0.9);
      });
      rect.addEventListener("mouseleave", () => {
        this.tip.classList.remove("show");
        marker.setAttribute("opacity", 0);
      });
      return this;
    }
  }

  function niceTicks(min, max, count) {
    if (!isFinite(min) || !isFinite(max) || min === max) return [min];
    const span = max - min;
    const raw = span / Math.max(1, count);
    const mag = Math.pow(10, Math.floor(Math.log10(raw)));
    const norm = raw / mag;
    let step;
    if (norm <= 1) step = 1; else if (norm <= 2) step = 2;
    else if (norm <= 2.5) step = 2.5; else if (norm <= 5) step = 5; else step = 10;
    step *= mag;
    const out = [];
    const start = Math.ceil(min / step) * step;
    for (let v = start; v <= max + step * 1e-9; v += step) out.push(Math.round(v / step) * step);
    return out;
  }

  /* ---------- 第 4 章：残差与模型检验 ---------- */

  /**
   * 第 4 章的全部残差（式 4.1–4.16），基于已拟合的 coxFit 结果。
   * 基线累积风险用 Breslow 估计 H0(t)=Σ_{t_j≤t} d_j/S0(β)。
   *
   * 返回：
   *   rC    Cox-Snell 残差（式 4.1）
   *   rCmod 修正 Cox-Snell（式 4.3：删失 +1）
   *   rM    鞅残差（式 4.6）
   *   rD    偏差残差（式 4.7）
   *   rS    未缩放 Schoenfeld（式 4.8），删失与最后一名死亡者为 null
   *   rSstar 缩放 Schoenfeld（式 4.18 前）：d·var(β)·rS
   *   rU    得分残差（式 4.13）
   *   dfbeta Δ_iβ̂（4.3.1 节）
   *   LD    近似似然位移（式 4.15）
   *   lmax  B=U var(β) U' 最大特征向量的归一化绝对值
   */
  function coxResiduals(rows, fit) {
    const n = rows.length;
    const p = fit.names.length;
    const time = rows.map((r) => Number(r.time));
    const status = rows.map((r) => Number(r.status));
    const X = rows.map((r) => fit.names.map((c) => Number(r[c])));
    const beta = fit.beta;
    const eta = X.map((x) => x.reduce((s, v, k) => s + v * beta[k], 0));
    const w = eta.map((e) => Math.exp(e));
    const uniqT = [...new Set(time)].sort((a, b) => a - b);
    const V = fit.cov;
    const d = status.reduce((a, b) => a + b, 0);

    // Breslow 基线累积风险，并给出每个个体的 H0(t_i)
    const H0 = new Array(n).fill(0);
    let H = 0;
    for (const t of uniqT) {
      let nd = 0, s0 = 0;
      for (let i = 0; i < n; i++) {
        if (time[i] >= t) s0 += w[i];
        if (time[i] === t && status[i] === 1) nd++;
      }
      if (nd > 0) H += nd / s0;
      for (let i = 0; i < n; i++) if (time[i] === t) H0[i] = H;
    }

    // 每个事件时刻的风险集、a_{ji}=E[X_j|R]（式 4.9）
    const rC = H0.map((h, i) => w[i] * h);
    const rCmod = rC.map((v, i) => v + (1 - status[i]));
    const rM = rC.map((v, i) => status[i] - v);
    const rD = rM.map((m, i) =>
      Math.sign(m) * Math.sqrt(Math.max(0, -2 * (m + status[i] * Math.log(Math.max(status[i] - m, 1e-300)))))
    );

    // Schoenfeld 与得分残差：逐个事件时刻累加
    const rS = Array.from({ length: n }, () => new Array(p).fill(null));
    const rU = Array.from({ length: n }, () => new Array(p).fill(0));
    // 得分残差：r_Uji = δ_i(x_ji − a_ji) + w_i Σ_{t_r≤t_i} (a_jr − x_ji) δ_r / S0_r
    for (const t of uniqT) {
      const D = [], R = [];
      for (let i = 0; i < n; i++) {
        if (time[i] === t && status[i] === 1) D.push(i);
        if (time[i] >= t) R.push(i);
      }
      if (!D.length) continue;
      let s0 = 0;
      for (const i of R) s0 += w[i];
      const a = new Array(p).fill(0);
      for (const i of R) for (let j = 0; j < p; j++) a[j] += X[i][j] * w[i];
      for (let j = 0; j < p; j++) a[j] /= s0;
      for (const i of D) {
        for (let j = 0; j < p; j++) {
          rS[i][j] = X[i][j] - a[j];
          rU[i][j] += X[i][j] - a[j];
        }
      }
      // 风险集内每个个体在该事件时刻的“未来信息”项
      for (let i = 0; i < n; i++) {
        if (time[i] < t) continue;
        for (let j = 0; j < p; j++) rU[i][j] += w[i] * (a[j] - X[i][j]) * D.length / s0;
      }
    }

    // 缩放 Schoenfeld：r* = d·var(β)·r_S（向量形式，式 4.18 之前的定义）
    const rSstar = rS.map((rs) => {
      if (rs === null || rs.every((v) => v === null)) return new Array(p).fill(null);
      return new Array(p).fill(0).map((_, j) => {
        let s = 0;
        for (let k = 0; k < p; k++) s += V[j][k] * rs[k];
        return d * s;
      });
    });

    // delta-beta 与似然位移（式 4.15）
    const dfbeta = rU.map((u) => new Array(p).fill(0).map((_, j) => {
      let s = 0;
      for (let k = 0; k < p; k++) s += V[j][k] * u[k];
      return s;
    }));
    const LD = rU.map((u, i) => {
      let s = 0;
      for (let a = 0; a < p; a++) for (let b = 0; b < p; b++) s += u[a] * V[a][b] * u[b];
      return s;
    });

    // B = U V U' 的最大特征向量（幂迭代），返回归一化绝对值
    const B = Array.from({ length: n }, () => new Array(n).fill(0));
    for (let i = 0; i < n; i++) {
      for (let k = 0; k < n; k++) {
        let s = 0;
        for (let a = 0; a < p; a++) for (let b = 0; b < p; b++) s += rU[i][a] * V[a][b] * rU[k][b];
        B[i][k] = s;
      }
    }
    let v = new Array(n).fill(1 / Math.sqrt(n));
    for (let it = 0; it < 200; it++) {
      const nv = new Array(n).fill(0);
      for (let i = 0; i < n; i++) for (let k = 0; k < n; k++) nv[i] += B[i][k] * v[k];
      let norm = Math.sqrt(nv.reduce((s, x) => s + x * x, 0));
      if (!(norm > 0)) break;
      let diff = 0;
      for (let i = 0; i < n; i++) { nv[i] /= norm; diff += Math.abs(nv[i] - v[i]); }
      v = nv;
      if (diff < 1e-13) break;
    }
    const lmax = v.map((x) => Math.abs(x));

    return { rC, rCmod, rM, rD, rS, rSstar, rU, dfbeta, LD, lmax, H0, eta, d };
  }

  /**
   * Grambsch–Therneau 比例风险检验（式 4.19 与 4.20）。
   * transform 把事件时间换成别的尺度："identity" | "log" | "rank" | "km"。
   * 返回每个变量的 χ²(1)、P 与全局 χ²(p)、P。
   */
  function phTest(rows, fit, opts = {}) {
    const res = coxResiduals(rows, fit);
    const p = fit.names.length;
    const time = rows.map((r) => Number(r.time));
    const status = rows.map((r) => Number(r.status));
    const evIdx = [];
    for (let i = 0; i < rows.length; i++) if (status[i] === 1) evIdx.push(i);
    const d = evIdx.length;
    let tt = evIdx.map((i) => time[i]);
    const tr = opts.transform || "km";
    if (tr === "log") tt = tt.map((v) => Math.log(v));
    if (tr === "rank") {
      const sorted = [...tt].sort((a, b) => a - b);
      tt = tt.map((v) => sorted.indexOf(v) + 1);
    }
    if (tr === "km") {
      // cox.zph 的 km 尺度是 1−S(τ−)：事件时刻“之前”的 KM 生存率，
      // 所以查表时取严格小于 τ 的最后一步
      const s = km(rows.map((r) => r.time), rows.map((r) => r.status));
      const stepAt = (t) => {
        let S = 1;
        for (const st of s.steps) { if (st.t < t) S = st.S; else break; }
        return S;
      };
      tt = tt.map((t) => 1 - stepAt(t));
    }
    const tbar = tt.reduce((a, b) => a + b, 0) / d;
    const ss = tt.reduce((a, b) => a + (b - tbar) * (b - tbar), 0);

    // 未缩放 Schoenfeld 矩阵（行 = 事件，列 = 变量）
    const S = evIdx.map((i) => res.rS[i]);
    const V = fit.cov;
    const u = tt.map((x) => x - tbar);
    const perVar = [];
    for (let j = 0; j < p; j++) {
      // 式 (4.19)：分子是 (Σ(τ−τ̄)·r*_Sj)²，r* = d·V·r_S；
      // 分母 d·var(β̂_j)·Σ(τ−τ̄)²，d 约掉后为
      //   χ²_j = d·(Σ(τ−τ̄)(V r_S)_j)² / (V_jj·Σ(τ−τ̄)²)
      let num = 0;
      for (let k = 0; k < d; k++) {
        let s = 0;
        for (let b = 0; b < p; b++) s += V[j][b] * (S[k] ? S[k][b] : 0);
        num += u[k] * s;
      }
      const den = V[j][j] * ss;
      const chi = den > 0 ? d * num * num / den : NaN;
      perVar.push({ name: fit.names[j], chisq: chi, p: pchisqUpper(chi, 1) });
    }
    // 全局 (4.20)：w = Σ(τ−τ̄)·r_S，统计量 w' V w / (Σ(τ−τ̄)²/d)
    const w = new Array(p).fill(0);
    for (let k = 0; k < d; k++) {
      if (!S[k]) continue;
      for (let j = 0; j < p; j++) w[j] += u[k] * S[k][j];
    }
    let q = 0;
    for (let a = 0; a < p; a++) for (let b = 0; b < p; b++) q += w[a] * V[a][b] * w[b];
    const chiG = ss > 0 ? q / (ss / d) : NaN;
    return { perVar, global: { chisq: chiG, df: p, p: pchisqUpper(chiG, p) }, transform: tr };
  }

  /**
   * R 的 cox.zph 所用的检验：在模型中加入 g(t)·X 后，对新增的 p 个系数
   * 做得分检验（在 β₂=0 处）。与式 (4.19)/(4.20) 的 Grambsch–Therneau
   * 统计量不同：cox.zph 用的是增广模型的得分检验，分母来自完整信息矩阵。
   *
   * g(t) 的四种尺度与 cox.zph 一致：
   *   identity = t, log = log t, rank = 秩, km = 1 − S(τ−)
   */
  function phTestScore(rows, fit, opts = {}) {
    const n = rows.length;
    const p = fit.names.length;
    const time = rows.map((r) => Number(r.time));
    const status = rows.map((r) => Number(r.status));
    const X = rows.map((r) => fit.names.map((c) => Number(r[c])));
    const beta = fit.beta;
    const eta = X.map((x) => x.reduce((s, v, k) => s + v * beta[k], 0));
    const w = eta.map((e) => Math.exp(e));
    const evIdx = [];
    for (let i = 0; i < n; i++) if (status[i] === 1) evIdx.push(i);
    const d = evIdx.length;
    let g = evIdx.map((i) => time[i]);
    const tr = opts.transform || "km";
    if (tr === "log") g = g.map((v) => Math.log(v));
    if (tr === "rank") {
      // 与 cox.zph 一致：对全部 n 个生存时间取平均秩（并列取平均），再取事件行
      const sorted = [...time].sort((a, b) => a - b);
      const rankOf = (v) => {
        let lo = sorted.indexOf(v), hi = sorted.lastIndexOf(v);
        return (lo + hi) / 2 + 1;
      };
      g = evIdx.map((i) => rankOf(time[i]));
    }
    if (tr === "km") {
      const s = km(time, status);
      const stepAt = (t) => {
        let S = 1;
        for (const st of s.steps) { if (st.t < t) S = st.S; else break; }
        return S;
      };
      g = evIdx.map((i) => 1 - stepAt(time[i]));
    }
    // 把 g 标准化成均值 0、标准差 1：g·X 的系数按比例缩放，χ² 不变，
    // 但增广矩阵的条件数从 1e10 降到 1e2 量级，否则求逆会丢光有效数字。
    const gbar = g.reduce((a, b) => a + b, 0) / d;
    const gsd = Math.sqrt(g.reduce((a, b) => a + (b - gbar) * (b - gbar), 0) / (d - 1)) || 1;
    const gc = g.map((v) => (v - gbar) / gsd);

    // 增广设计 [X, g·X]，在 β₂ = 0 处算得分与信息矩阵
    const q = 2 * p;
    const U = new Array(q).fill(0);
    const I = Array.from({ length: q }, () => new Array(q).fill(0));
    for (let k = 0; k < d; k++) {
      const i = evIdx[k];
      const t = time[i];
      const R = [];
      for (let l = 0; l < n; l++) if (time[l] >= t) R.push(l);
      let s0 = 0;
      for (const l of R) s0 += w[l];
      const z = new Array(q).fill(0);
      for (let j = 0; j < p; j++) { z[j] = X[i][j]; z[p + j] = gc[k] * X[i][j]; }
      const zbar = new Array(q).fill(0);
      for (const l of R) for (let j = 0; j < p; j++) {
        zbar[j] += w[l] * X[l][j] / s0;
        zbar[p + j] += w[l] * gc[k] * X[l][j] / s0;
      }
      for (let a = 0; a < q; a++) U[a] += z[a] - zbar[a];
      // 每个事件时刻的 z 是固定的（g 取该时刻的值），信息矩阵用
      // S2/S0 − (S1/S0)(S1/S0)'，S1、S2 直接对风险集求和
      const s1 = new Array(q).fill(0);
      const s2 = Array.from({ length: q }, () => new Array(q).fill(0));
      for (const l of R) {
        for (let a = 0; a < q; a++) {
          const za = a < p ? X[l][a] : gc[k] * X[l][a - p];
          s1[a] += w[l] * za;
          for (let b = 0; b < q; b++) {
            const zb = b < p ? X[l][b] : gc[k] * X[l][b - p];
            s2[a][b] += w[l] * za * zb;
          }
        }
      }
      for (let a = 0; a < q; a++) for (let b = 0; b < q; b++) {
        I[a][b] += s2[a][b] / s0 - (s1[a] / s0) * (s1[b] / s0);
      }
    }
    // 单个变量：与 cox.zph 一致，只把该变量的时变项与原始 p 个变量
    // 一起放进子模型，其余时变项当作不存在
    const perVar = [];
    for (let j = 0; j < p; j++) {
      const cols = [];
      for (let a = 0; a < p; a++) cols.push(a);
      cols.push(p + j);
      const sub = cols.map((a) => cols.map((b) => I[a][b]));
      const inv = invert(sub);
      // 与 cox.zph 的 solve(imat, u) %*% u 一致：u = (0,…,0, U_{p+j})，
      // 所以 χ² = U² · (V 的右下角元素)
      const chi = U[p + j] * U[p + j] * inv[p][p];
      perVar.push({ name: fit.names[j], chisq: chi, p: pchisqUpper(chi, 1) });
    }
    // 全局：u₂' V₂₂⁻¹ u₂，V₂₂ 是增广块（含原始变量的调整）
    const invAll = invert(I);
    let chiG = 0;
    for (let a = 0; a < p; a++) for (let b = 0; b < p; b++) {
      chiG += U[p + a] * invAll[p + a][p + b] * U[p + b];
    }
    return { perVar, global: { chisq: chiG, df: p, p: pchisqUpper(chiG, p) }, transform: tr };
  }

  /** 高斯消元求逆（带部分主元），用于 phTestScore */
  function invert(M) {
    const n = M.length;
    const A = M.map((row, i) => row.concat(new Array(n).fill(0).map((_, j) => (i === j ? 1 : 0))));
    for (let i = 0; i < n; i++) {
      let piv = i;
      for (let r = i + 1; r < n; r++) if (Math.abs(A[r][i]) > Math.abs(A[piv][i])) piv = r;
      [A[i], A[piv]] = [A[piv], A[i]];
      const d = A[i][i];
      if (Math.abs(d) < 1e-12) return A.map((r) => r.slice(n));
      for (let c = 0; c < 2 * n; c++) A[i][c] /= d;
      for (let r = 0; r < n; r++) {
        if (r === i) continue;
        const f = A[r][i];
        if (f === 0) continue;
        for (let c = 0; c < 2 * n; c++) A[r][c] -= f * A[i][c];
      }
    }
    return A.map((r) => r.slice(n));
  }

  /**
   * LOWESS（Cleveland 1979）：局部线性回归 + 三次权函数。
   * x 需已排序；frac 是参与局部拟合的点的比例。返回与 x 等长的 ŷ。
   * 用于第 4 章残差图上的平滑曲线。
   */
  function lowess(x, y, frac = 0.6, steps = 3) {
    const n = x.length;
    if (n < 3) return y.slice();
    const k = Math.max(3, Math.min(n, Math.round(frac * n)));
    const work = y.slice();
    let fit = y.slice();
    for (let pass = 0; pass < steps; pass++) {
      const out = new Array(n);
      for (let i = 0; i < n; i++) {
        // 以 x_i 为中心取最近的 k 个点
        const d = x.map((v, j) => [Math.abs(v - x[i]), j]).sort((a, b) => a[0] - b[0]);
        const idx = d.slice(0, k).map((t) => t[1]);
        const h = Math.max(1e-12, d[k - 1][0]);
        let sw = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
        for (const j of idx) {
          const u = Math.min(1, Math.abs(x[j] - x[i]) / h);
          const w = Math.pow(1 - u * u * u, 3);
          sw += w; sx += w * x[j]; sy += w * work[j];
          sxx += w * x[j] * x[j]; sxy += w * x[j] * work[j];
        }
        const den = sw * sxx - sx * sx;
        const b = Math.abs(den) > 1e-12 ? (sw * sxy - sx * sy) / den : 0;
        const a = (sy - b * sx) / (sw || 1);
        out[i] = a + b * x[i];
      }
      fit = out;
      // 稳健化：按残差中位绝对值的 6 倍定带宽，biweight 降权后再平滑一遍
      const res = y.map((v, j) => v - fit[j]);
      const s = res.map(Math.abs).sort((a, b) => a - b)[Math.floor(n / 2)] || 1e-9;
      for (let j = 0; j < n; j++) {
        const u = res[j] / (6 * s);
        work[j] = fit[j] + (Math.abs(u) < 1 ? Math.pow(1 - u * u, 2) * res[j] : 0);
      }
    }
    return fit;
  }

  /* ---------- 导出 ---------- */

  global.Surv = {
    km, nelsonAalen, logrank, logrankTrend, coxFit, cumInc, rmst,
    kmAt, tdROC, tdROCNN, lassoPath, gonenHeller, concordance,
    coxResiduals, phTest, phTestScore, lowess,
    aftFit, aftLinear, aftPercentile, aftSurv, aftErr, phParamFit,
    pnorm, qnorm, pchisq, pchisqUpper, lgamma, erf,
    dist, Chart, fmt, niceTicks,
  };
})(window);
