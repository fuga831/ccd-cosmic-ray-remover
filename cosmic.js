// CCD 分光データの宇宙線除去（remove_cosmic_rays.py と同じアルゴリズムの JavaScript 版）
// ブラウザでは window.Cosmic、Node.js では require('./cosmic.js') で使えます。
(function (root) {
  "use strict";

  // ファイルのバイト列を文字列にする（UTF-8 / UTF-16 / BOM 付き / Shift_JIS に対応）
  function decode(buffer) {
    const b = new Uint8Array(buffer);
    if (b[0] === 0xff && b[1] === 0xfe) return new TextDecoder("utf-16le").decode(b);
    if (b[0] === 0xfe && b[1] === 0xff) return new TextDecoder("utf-16be").decode(b);
    // BOM なし UTF-16（2バイトおきに 0 が並ぶ）
    let z0 = 0, z1 = 0;
    for (let i = 0; i < Math.min(b.length, 2000); i += 2) { if (b[i] === 0) z0++; if (b[i + 1] === 0) z1++; }
    if (z1 > 100 && z0 < 5) return new TextDecoder("utf-16le").decode(b);
    if (z0 > 100 && z1 < 5) return new TextDecoder("utf-16be").decode(b);
    try { return new TextDecoder("utf-8", { fatal: true }).decode(b); }
    catch (e) { return new TextDecoder("shift_jis").decode(b); }
  }

  const isNum = (s) => s.trim() !== "" && isFinite(Number(s));

  // 1行を区切る（タブ → カンマ → セミコロン → 空白 の順に判定）
  function splitter(sample) {
    if (sample.includes("\t")) return (l) => l.split("\t").map((s) => s.trim());
    if (sample.includes(",")) return (l) => l.split(",").map((s) => s.trim());
    if (sample.includes(";")) return (l) => l.split(";").map((s) => s.trim());
    return (l) => l.trim().split(/\s+/);
  }

  // 表形式のテキストを読み込む
  // 見出し行: 先頭が空欄（または何か1つ）+ 検出波長、データ行: 時刻 + カウント（1行 = 1フレーム）
  // 見出しの前に測定条件などの行があっても読み飛ばす
  function parse(text) {
    text = text.replace(/^﻿/, "");
    const all = text.split(/\r\n|\r|\n/);
    const lines = [];
    all.forEach((l, i) => { if (l.trim() !== "") lines.push({ l, no: i + 1 }); });
    if (lines.length < 2) throw new Error("データ行がありません");
    const split = splitter(lines[Math.min(lines.length - 1, 1)].l);

    // 「数値が2つ以上ある行」が続いている最初の位置を見出し行とする
    const nNum = (l) => split(l).filter(isNum).length;
    let h = 0;
    while (h < lines.length - 1 && !(nNum(lines[h].l) >= 2 && nNum(lines[h + 1].l) >= 2)) h++;

    const header = split(lines[h].l);
    if (header.length && header[header.length - 1] === "") header.pop();
    // 空白区切りで先頭の空欄が消えている場合は、見出しが1列少なくなる
    const first = split(lines[h + 1].l).filter((s) => s !== "");
    const wlCells = header.length === first.length - 1 ? header : header.slice(1);
    const badWl = wlCells.findIndex((s) => !isNum(s));
    if (badWl >= 0) {
      throw new Error(`${lines[h].no} 行目（検出波長の見出し）の ${badWl + 2} 列目「${wlCells[badWl].slice(0, 30)}」が数値ではありません。` +
        "1行目は「空欄 + 検出波長」、2行目以降は「時刻 + カウント」の形式にしてください");
    }
    const wl = wlCells.map(Number);
    const nPix = wl.length;
    if (nPix < 2) {
      throw new Error(`見出し行の検出波長が ${nPix} 個しかありません。2列だけのファイル（1本のスペクトルや時間変化）には対応していません`);
    }
    const time = [];
    const counts = []; // Float64Array の配列（フレームごと）
    for (let i = h + 1; i < lines.length; i++) {
      const cells = split(lines[i].l);
      if (cells.length && cells[cells.length - 1] === "") cells.pop();
      if (cells.length !== nPix + 1) {
        throw new Error(`${lines[i].no} 行目の列数が合いません（見出し ${nPix} ピクセル, この行 ${cells.length - 1} 列）`);
      }
      const bad = cells.findIndex((s) => !isNum(s));
      if (bad >= 0) throw new Error(`${lines[i].no} 行目の ${bad + 1} 列目「${cells[bad].slice(0, 30)}」が数値ではありません`);
      time.push(Number(cells[0]));
      const row = new Float64Array(nPix);
      for (let j = 0; j < nPix; j++) row[j] = Number(cells[j + 1]);
      counts.push(row);
    }
    return { wl, time, counts, skipped: h };
  }

  function median(arr) {
    const s = Array.from(arr).sort((a, b) => a - b);
    const n = s.length, h = n >> 1;
    return n % 2 ? s[h] : (s[h - 1] + s[h]) / 2;
  }

  // numpy.quantile と同じ線形補間
  function quantileSorted(sorted, q) {
    const pos = (sorted.length - 1) * q;
    const lo = Math.floor(pos), hi = Math.ceil(pos);
    return sorted[lo] + (sorted[hi] - sorted[lo]) * (pos - lo);
  }

  // 各グループの各ピクセルの中央値 med[g][p]
  function groupMedians(counts, nRepeat) {
    const nGroups = counts.length / nRepeat, nPix = counts[0].length;
    const med = [];
    const buf = new Float64Array(nRepeat);
    for (let g = 0; g < nGroups; g++) {
      const m = new Float64Array(nPix);
      for (let p = 0; p < nPix; p++) {
        for (let k = 0; k < nRepeat; k++) buf[k] = counts[g * nRepeat + k][p];
        m[p] = median(buf);
      }
      med.push(m);
    }
    return med;
  }

  // σ² = read² + gain × 信号 をデータから推定
  // levelOf(f): フレーム f の各ピクセルの「その場所の信号レベル」
  function estimateNoise(counts, levelOf) {
    const nPix = counts[0].length;
    const N = counts.length * nPix;
    const level = new Float64Array(N), resid = new Float64Array(N);
    let i = 0;
    for (let f = 0; f < counts.length; f++) {
      const m = levelOf(f);
      for (let p = 0; p < nPix; p++, i++) {
        level[i] = m[p];
        resid[i] = counts[f][p] - m[p];
      }
    }
    const sortedLevel = Float64Array.from(level).sort();
    const edges = [];
    for (let e = 0; e <= 20; e++) edges.push(quantileSorted(sortedLevel, e / 20));

    const xs = [], vs = [];
    for (let b = 0; b < 20; b++) {
      const lo = edges[b], hi = edges[b + 1];
      const lv = [], rs = [];
      for (let j = 0; j < N; j++) {
        if (level[j] >= lo && level[j] <= hi) {
          lv.push(level[j]);
          if (resid[j] !== 0) rs.push(Math.abs(resid[j]));
        }
      }
      if (lv.length < 200 || rs.length < 100) continue;
      const sigma = 1.4826 * median(rs);
      xs.push(median(lv));
      vs.push(sigma * sigma);
    }
    if (xs.length < 2) return { readNoise: 3, gain: 0.2 }; // データが少なすぎるときの保険

    // 最小二乗で直線あてはめ（numpy.polyfit(xs, vs, 1) と同じ）
    const n = xs.length;
    const mx = xs.reduce((a, b) => a + b, 0) / n;
    const mv = vs.reduce((a, b) => a + b, 0) / n;
    let sxx = 0, sxv = 0;
    for (let j = 0; j < n; j++) {
      sxx += (xs[j] - mx) ** 2;
      sxv += (xs[j] - mx) * (vs[j] - mv);
    }
    let gain = sxx > 0 ? sxv / sxx : 0;  // 信号レベルが1種類しかないときは傾き 0
    let read2 = mv - gain * mx;
    gain = Math.max(gain, 1e-3);
    read2 = Math.max(read2, 1.0);
    return { readNoise: Math.sqrt(read2), gain };
  }

  // 1回測定のときの除去
  // (a) スペクトル内で前後5ピクセルの中央値よりとがっている かつ
  // (b) 隣の励起波長（前後の行）の同じピクセルより大きい 点を宇宙線とみなし、
  // 見つけた点から左右に最大 grow ピクセル、(b) が growThreshold を超える点まで広げる。
  // 置き換えは、同じスペクトル内で両側の正常な点を直線でつないだ値。
  function cleanSingle(counts, o) {
    const nFrames = counts.length, nPix = counts[0].length;
    if (nFrames < 2) throw new Error("1回測定のときは、励起波長が2つ以上必要です");
    const W = 5, half = W >> 1;
    const buf = new Float64Array(W);
    const local = counts.map((row) => {
      const m = new Float64Array(nPix);
      for (let p = 0; p < nPix; p++) {
        for (let k = 0; k < W; k++) buf[k] = row[Math.min(nPix - 1, Math.max(0, p - half + k))];
        m[p] = median(buf);
      }
      return m;
    });

    let { readNoise, gain } = o;
    if (readNoise == null || gain == null) {
      const est = estimateNoise(counts, (f) => local[f]);
      if (readNoise == null) readNoise = est.readNoise;
      if (gain == null) gain = est.gain;
    }

    const mask = counts.map(() => new Uint8Array(nPix));
    const cleaned = counts.map((r) => Float64Array.from(r));
    for (let f = 0; f < nFrames; f++) {
      const y = counts[f], lc = local[f], mk = mask[f];
      const prev = counts[f === 0 ? 1 : f - 1], next = counts[f === nFrames - 1 ? nFrames - 2 : f + 1];
      const zCross = new Float64Array(nPix);
      for (let p = 0; p < nPix; p++) {
        const s = Math.sqrt(readNoise * readNoise + gain * Math.max(lc[p], 0));
        const zSharp = (y[p] - lc[p]) / s;
        zCross[p] = (y[p] - Math.max(prev[p], next[p])) / s;
        if (zSharp > o.threshold && zCross[p] > o.threshold) mk[p] = 1;
      }
      for (let it = 0; it < o.grow; it++) {
        const add = [];
        for (let p = 0; p < nPix; p++) {
          if (mk[p]) continue;
          const nb = (p > 0 && mk[p - 1]) || (p < nPix - 1 && mk[p + 1]);
          if (nb && zCross[p] > o.growThreshold) add.push(p);
        }
        if (!add.length) break;
        for (const p of add) mk[p] = 1;
      }
      // 直線補間（numpy.interp と同じ: 端は最寄りの正常値）
      let lastGood = -1;
      for (let p = 0; p <= nPix; p++) {
        if (p < nPix && mk[p]) continue;
        if (p - lastGood > 1) {
          for (let q = lastGood + 1; q < p; q++) {
            if (lastGood < 0 && p >= nPix) cleaned[f][q] = y[q];
            else if (lastGood < 0) cleaned[f][q] = y[p];
            else if (p >= nPix) cleaned[f][q] = y[lastGood];
            else cleaned[f][q] = y[lastGood] + (y[p] - y[lastGood]) * (q - lastGood) / (p - lastGood);
          }
        }
        lastGood = p;
      }
    }
    let nMasked = 0;
    for (const mk of mask) for (let p = 0; p < nPix; p++) nMasked += mk[p];
    return { cleaned, mask, averaged: cleaned, readNoise, gain, badFrames: [], nMasked, nGroups: nFrames, method: "single" };
  }

  // 宇宙線除去の本体（測定回数が1なら cleanSingle、2以上なら繰り返し測定どうしを比較）
  function clean(counts, opts) {
    const o = Object.assign(
      { nRepeat: 5, threshold: 8, growThreshold: 4, grow: 3, readNoise: null, gain: null, badFrameFraction: 0.3 },
      opts || {}
    );
    const nR = o.nRepeat, nFrames = counts.length, nPix = counts[0].length;
    if (nFrames % nR !== 0) {
      throw new Error(`フレーム数 ${nFrames} が繰り返し回数 ${nR} で割り切れません`);
    }
    if (nR === 1) return cleanSingle(counts, o);
    const nGroups = nFrames / nR;
    const med = groupMedians(counts, nR);

    let { readNoise, gain } = o;
    if (readNoise == null || gain == null) {
      const est = estimateNoise(counts, (f) => med[Math.floor(f / nR)]);
      if (readNoise == null) readNoise = est.readNoise;
      if (gain == null) gain = est.gain;
    }

    const mask = counts.map(() => new Uint8Array(nPix));
    const cleaned = counts.map((r) => Float64Array.from(r));
    const badFrames = [];
    const z = new Float64Array(nPix);

    for (let g = 0; g < nGroups; g++) {
      const m = med[g];
      for (let k = 0; k < nR; k++) {
        const f = g * nR + k, row = counts[f], mk = mask[f];
        for (let p = 0; p < nPix; p++) {
          const s = Math.sqrt(readNoise * readNoise + gain * Math.max(m[p], 0));
          z[p] = Math.abs((row[p] - m[p]) / s);
          if (z[p] > o.threshold) mk[p] = 1;
        }
        // 両隣（宇宙線のすそ）
        const add = [];
        for (let p = 0; p < nPix; p++) {
          if (mk[p]) continue;
          const nb = (p > 0 && mk[p - 1]) || (p < nPix - 1 && mk[p + 1]);
          if (nb && z[p] > o.growThreshold) add.push(p);
        }
        for (const p of add) mk[p] = 1;
        // フレーム全体がおかしい場合は丸ごと置き換え
        let cnt = 0;
        for (let p = 0; p < nPix; p++) cnt += mk[p];
        if (cnt / nPix > o.badFrameFraction) {
          mk.fill(1);
          badFrames.push(f);
        }
      }
      // 置き換え: 同じピクセルで「スパイクでない回」の平均
      for (let p = 0; p < nPix; p++) {
        let sum = 0, n = 0;
        for (let k = 0; k < nR; k++) {
          const f = g * nR + k;
          if (!mask[f][p]) { sum += counts[f][p]; n++; }
        }
        const rep = n > 0 ? sum / n : m[p];
        for (let k = 0; k < nR; k++) {
          const f = g * nR + k;
          if (mask[f][p]) cleaned[f][p] = rep;
        }
      }
    }

    // 5回平均
    const averaged = [];
    for (let g = 0; g < nGroups; g++) {
      const a = new Float64Array(nPix);
      for (let k = 0; k < nR; k++) {
        const r = cleaned[g * nR + k];
        for (let p = 0; p < nPix; p++) a[p] += r[p];
      }
      for (let p = 0; p < nPix; p++) a[p] /= nR;
      averaged.push(a);
    }

    let nMasked = 0;
    for (const mk of mask) for (let p = 0; p < nPix; p++) nMasked += mk[p];

    return { cleaned, mask, averaged, readNoise, gain, badFrames, nMasked, nGroups, method: "repeat" };
  }

  // Python の "%.6g" に相当
  function g6(x) {
    if (x === 0) return "0";
    let s = x.toPrecision(6);
    if (s.includes("e")) {
      let [mant, exp] = s.split("e");
      if (mant.includes(".")) mant = mant.replace(/0+$/, "").replace(/\.$/, "");
      const sign = exp[0] === "-" ? "-" : "+";
      exp = exp.replace(/^[+-]/, "").padStart(2, "0");
      return `${mant}e${sign}${exp}`;
    }
    if (s.includes(".")) s = s.replace(/0+$/, "").replace(/\.$/, "");
    return s;
  }

  // 小数点以下 d 桁に丸めて文字列化（Python と同じく、ちょうど半分のときは偶数側へ）
  function fixed(v, d) {
    const k = 10 ** d, s = v * k, fl = Math.floor(s);
    if (Math.abs(s - fl - 0.5) < 1e-9) {
      const r = fl % 2 === 0 ? fl : fl + 1;
      return (r / k).toFixed(d);
    }
    return v.toFixed(d);
  }

  function toTable(firstHeader, colHeader, firstCol, rows, decimals) {
    const out = [firstHeader + "\t" + colHeader.map(g6).join("\t")];
    for (let i = 0; i < rows.length; i++) {
      const cells = Array.from(rows[i], (v) => fixed(v, decimals));
      out.push(g6(firstCol[i]) + "\t" + cells.join("\t"));
    }
    return out.join("\r\n") + "\r\n";
  }

  function spikesCsv(raw, res, wl, ex, nRepeat) {
    const out = ["frame,repeat,excitation_nm,emission_nm,original,replaced"];
    for (let f = 0; f < res.mask.length; f++) {
      const g = Math.floor(f / nRepeat), k = f % nRepeat;
      for (let p = 0; p < wl.length; p++) {
        if (res.mask[f][p]) {
          out.push(`${f + 1},${k + 1},${g6(ex[g])},${wl[p].toFixed(3)},${g6(raw[f][p])},${fixed(res.cleaned[f][p], 1)}`);
        }
      }
    }
    return out.join("\n") + "\n";
  }

  const api = { decode, parse, clean, toTable, spikesCsv, g6 };
  if (typeof module !== "undefined" && module.exports) module.exports = api;
  else root.Cosmic = api;
})(typeof window !== "undefined" ? window : globalThis);
