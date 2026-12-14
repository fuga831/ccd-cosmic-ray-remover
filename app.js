// 画面の操作（ファイル読み込み、グラフ表示、ダウンロード）
(function () {
  "use strict";
  const $ = (id) => document.getElementById(id);
  const state = { name: "", data: null, res: null, ex: [], nRepeat: 5, hmMode: "exem", unit: "nm" };

  // ---------- 単位（nm / eV）----------
  // E [eV] = hc / λ = 1239.84193 / λ[nm]
  const HC = 1239.84193;
  const conv = (nm) => (state.unit === "eV" ? HC / nm : nm);
  const exLabel = (nm) => (state.unit === "eV" ? `${(HC / nm).toFixed(3)} eV` : `${nm} nm`);
  const axisTitle = (kind) => (state.unit === "eV" ? `${kind}エネルギー [eV]` : `${kind}波長 [nm]`);
  const hoverFmt = () => (state.unit === "eV" ? ":.4f} eV" : ":.1f} nm");

  const dark = () => window.matchMedia("(prefers-color-scheme: dark)").matches;
  const baseLayout = () => ({
    margin: { l: 60, r: 20, t: 36, b: 48 },
    paper_bgcolor: "rgba(0,0,0,0)", plot_bgcolor: "rgba(0,0,0,0)",
    font: { color: dark() ? "#e3e8ef" : "#1c2430", size: 12 },
    xaxis: { title: { text: axisTitle("検出") }, gridcolor: dark() ? "#2e3743" : "#e5e8ec" },
    yaxis: { gridcolor: dark() ? "#2e3743" : "#e5e8ec" },
  });
  const plotCfg = { responsive: true, displaylogo: false,
    toImageButtonOptions: { format: "png", scale: 2 } };

  // ---------- ファイル読み込み ----------
  const drop = $("drop"), fileInput = $("file");
  drop.addEventListener("click", () => fileInput.click());
  drop.addEventListener("keydown", (e) => { if (e.key === "Enter" || e.key === " ") fileInput.click(); });
  drop.addEventListener("dragover", (e) => { e.preventDefault(); drop.classList.add("over"); });
  drop.addEventListener("dragleave", () => drop.classList.remove("over"));
  drop.addEventListener("drop", (e) => {
    e.preventDefault(); drop.classList.remove("over");
    if (e.dataTransfer.files[0]) loadFile(e.dataTransfer.files[0]);
  });
  fileInput.addEventListener("change", () => { if (fileInput.files[0]) loadFile(fileInput.files[0]); });

  function loadFile(file) {
    const reader = new FileReader();
    reader.onload = () => {
      try {
        state.name = file.name.replace(/\.[^.]+$/, "");
        state.data = Cosmic.parse(Cosmic.decode(reader.result));
        run();
      } catch (err) { showError(`${file.name}: ${err.message}`); }
    };
    reader.readAsArrayBuffer(file);
  }

  ["exStart", "exEnd", "exStep", "threshold", "grow"].forEach((id) =>
    $(id).addEventListener("change", () => { if (state.data) run(); }));

  function showError(msg) {
    $("error").textContent = "読み込めませんでした: " + msg;
    $("error").classList.remove("hidden");
    $("results").classList.add("hidden");
  }

  // ---------- 計算 ----------
  function run() {
    $("error").classList.add("hidden");
    try {
      const exStart = Number($("exStart").value), exEnd = Number($("exEnd").value), exStep = Number($("exStep").value);
      const nEx = Math.round((exEnd - exStart) / exStep) + 1;
      const nFrames = state.data.counts.length;
      if (!(nEx >= 1) || nFrames % nEx !== 0) {
        throw new Error(`行数 ${nFrames} が励起波長の数 ${nEx}（${exStart}–${exEnd} nm, ${exStep} nm 刻み）で割り切れません。励起波長の設定を確認してください`);
      }
      const nRepeat = nFrames / nEx;
      const res = Cosmic.clean(state.data.counts, {
        nRepeat, threshold: Number($("threshold").value), growThreshold: Number($("grow").value),
      });
      state.res = res;
      state.nRepeat = nRepeat;
      state.ex = Array.from({ length: res.nGroups }, (_, i) => +(exStart + exStep * i).toFixed(6));
    } catch (err) { showError(err.message); return; }
    $("results").classList.remove("hidden");
    renderSummary();
    renderExSelect();
    renderSpectra();
    renderHeatmap();
  }

  function renderSummary() {
    const { data, res, ex, nRepeat } = state;
    const nPix = data.wl.length, total = data.counts.length * nPix;
    $("fname").textContent = state.name + (data.skipped ? `（先頭 ${data.skipped} 行を読み飛ばしました）` : "");
    const stat = (v, label) => `<div class="stat"><b>${v}</b><small>${label}</small></div>`;
    $("stats").innerHTML =
      stat(`${data.counts.length} × ${nPix}`, "フレーム × ピクセル") +
      stat(`${data.wl[0].toFixed(1)}–${data.wl[nPix - 1].toFixed(1)} nm`, "検出波長") +
      stat(`${ex[0]}–${ex[ex.length - 1]} nm`, `励起波長（${res.nGroups} 条件 × ${nRepeat} 回）`) +
      stat(res.method === "single" ? "スペクトル内＋隣の励起波長" : `${nRepeat} 回の比較`, "判定方法") +
      stat(res.nMasked.toLocaleString(), `置き換えた点（${(100 * res.nMasked / total).toFixed(2)} %）`) +
      stat(`√(${res.readNoise.toFixed(2)}² + ${res.gain.toFixed(3)}×信号)`, "推定したノイズ σ");
    $("warnings").innerHTML = res.badFrames.map((f) => {
      const g = Math.floor(f / nRepeat), k = f % nRepeat;
      return `<div class="warn">第 ${f + 1} フレーム（励起 ${ex[g]} nm の ${k + 1} 回目）はフレーム全体が異常だったため、他の回の平均で丸ごと置き換えました。</div>`;
    }).join("");
  }

  function renderExSelect() {
    const sel = $("exSelect"), prev = sel.value;
    const counts = state.ex.map((_, g) => {
      let n = 0;
      for (let k = 0; k < state.nRepeat; k++) for (const v of state.res.mask[g * state.nRepeat + k]) n += v;
      return n;
    });
    sel.innerHTML = state.ex.map((e, g) => `<option value="${g}">${exLabel(e)}（${counts[g]} 点置換）</option>`).join("");
    if (prev !== "" && +prev < state.ex.length) sel.value = prev;
  }
  $("exSelect").addEventListener("change", renderSpectra);
  $("prevEx").addEventListener("click", () => stepEx(-1));
  $("nextEx").addEventListener("click", () => stepEx(1));
  function stepEx(d) {
    const sel = $("exSelect");
    sel.value = Math.min(state.ex.length - 1, Math.max(0, +sel.value + d));
    renderSpectra();
  }

  // ---------- スペクトル ----------
  function renderSpectra() {
    const g = +$("exSelect").value || 0, { data, res, nRepeat } = state;
    const colors = ["#2563eb", "#e8590c", "#2f9e44", "#c2255c", "#7048e8", "#0c8599", "#868e96"];
    const traces = (rows) => Array.from({ length: nRepeat }, (_, k) => ({
      x: data.wl.map(conv), y: Array.from(rows[g * nRepeat + k]), type: "scattergl", mode: "lines",
      name: `${k + 1} 回目`, line: { width: 1, color: colors[k % colors.length] },
    }));
    // 縦軸は除去後に合わせる（除去前のスパイクは画面外にはみ出す）
    let lo = Infinity, hi = -Infinity;
    for (let k = 0; k < nRepeat; k++) for (const v of res.cleaned[g * nRepeat + k]) { lo = Math.min(lo, v); hi = Math.max(hi, v); }
    const yr = [Math.min(0, lo), hi * 1.15];
    const layout = (title) => {
      const l = baseLayout();
      l.title = { text: title, font: { size: 14 } };
      l.yaxis.title = { text: "カウント" };
      l.yaxis.range = yr;
      l.legend = { orientation: "h", y: 1.0, x: 1, xanchor: "right", yanchor: "bottom", font: { size: 10 } };
      return l;
    };
    Plotly.react("before", traces(data.counts), layout(`除去前（励起 ${exLabel(state.ex[g])}）`), plotCfg);
    Plotly.react("after", traces(res.cleaned), layout(`除去後（励起 ${exLabel(state.ex[g])}）`), plotCfg);
  }

  // ---------- 単位の切り替え ----------
  $("unitSwitch").addEventListener("click", (e) => {
    const b = e.target.closest("button[data-unit]");
    if (!b || b.dataset.unit === state.unit) return;
    state.unit = b.dataset.unit;
    document.querySelectorAll("#unitSwitch button").forEach((x) => x.setAttribute("aria-pressed", String(x === b)));
    if (state.res) { renderExSelect(); renderSpectra(); renderHeatmap(); }
  });

  // ---------- ヒートマップ ----------
  $("hmModes").addEventListener("click", (e) => {
    const b = e.target.closest("button[data-mode]");
    if (!b) return;
    state.hmMode = b.dataset.mode;
    document.querySelectorAll("#hmModes button").forEach((x) => x.setAttribute("aria-pressed", String(x === b)));
    renderHeatmap();
  });

  ["zmin", "zmax"].forEach((id) => $(id).addEventListener("input", () => { if (state.res) renderHeatmap(); }));
  $("zAuto").addEventListener("click", () => {
    $("zmin").value = ""; $("zmax").value = "";
    if (state.res) renderHeatmap();
  });

  function range(rows) {
    let lo = Infinity, hi = -Infinity;
    for (const r of rows) for (const v of r) { if (v < lo) lo = v; if (v > hi) hi = v; }
    return [lo, hi];
  }

  function renderHeatmap() {
    const { data, res, ex, nRepeat, hmMode } = state;
    let z, y, ytitle, hover, title;
    // 色の範囲は除去後のデータで決める（除去前の表示でも同じ範囲）
    let [zmin, zmax] = hmMode === "exem" ? range(res.averaged) : range(res.cleaned);
    // 入力欄に数値があればそちらを優先。空欄には自動の値を薄く表示しておく
    $("zmin").placeholder = Math.round(zmin);
    $("zmax").placeholder = Math.round(zmax);
    if ($("zmin").value !== "") zmin = Number($("zmin").value);
    if ($("zmax").value !== "") zmax = Number($("zmax").value);
    if (hmMode === "exem") {
      z = res.averaged.map((r) => Array.from(r));
      y = ex.map(conv);
      ytitle = axisTitle("励起");
      title = nRepeat > 1 ? `励起-発光マップ（宇宙線除去後・${nRepeat} 回平均）` : "励起-発光マップ（宇宙線除去後）";
      hover = `検出 %{x${hoverFmt()}<br>励起 %{y${hoverFmt()}<br>%{z:.0f}<extra></extra>`;
    } else {
      const rows = hmMode === "raw" ? data.counts : res.cleaned;
      z = rows.map((r) => Array.from(r));
      y = rows.map((_, f) => f + 1);
      ytitle = "フレーム番号";
      title = hmMode === "raw" ? "全フレーム（除去前）" : "全フレーム（除去後）";
      const text = rows.map((_, f) => {
        const lab = `励起 ${exLabel(ex[Math.floor(f / nRepeat)])}・${(f % nRepeat) + 1} 回目`;
        return data.wl.map(() => lab);
      });
      return draw({ z, y, text, hover: `検出 %{x${hoverFmt()}<br>%{text}<br>%{z:.0f}<extra></extra>` });
    }
    return draw({ z, y, hover });

    function draw(extra) {
      const trace = {
        type: "heatmap", x: data.wl.map(conv), y: extra.y, z: extra.z, text: extra.text,
        hovertemplate: extra.hover, colorscale: "Jet", zmin, zmax, zsmooth: false,
        colorbar: { title: { text: "カウント", side: "right" }, thickness: 14 },
      };
      const l = baseLayout();
      l.title = { text: title, font: { size: 14 } };
      l.yaxis.title = { text: ytitle };
      l.margin.r = 10;
      Plotly.react("heatmap", [trace], l, plotCfg);
    }
  }

  // ---------- ダウンロード ----------
  function download(text, name) {
    const blob = new Blob([text], { type: "text/plain" });
    const a = document.createElement("a");
    a.href = URL.createObjectURL(blob);
    a.download = name;
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 1000);
  }
  $("dlCleaned").addEventListener("click", () =>
    download(Cosmic.toTable("", state.data.wl, state.data.time, state.res.cleaned, 1), `${state.name}_cleaned.txt`));
  $("dlAveraged").addEventListener("click", () =>
    download(Cosmic.toTable("Ex\\Em", state.data.wl, state.ex, state.res.averaged, 2), `${state.name}_averaged.txt`));
  $("dlSpikes").addEventListener("click", () =>
    download(Cosmic.spikesCsv(state.data.counts, state.res, state.data.wl, state.ex, state.nRepeat), `${state.name}_spikes.csv`));
})();
