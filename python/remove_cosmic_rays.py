#!/usr/bin/env python3
"""
CCD 分光データの宇宙線（スパイク）除去スクリプト

想定するデータ形式（タブ・カンマ・空白区切りのテキスト）:
    見出し行   : 先頭が空欄、その後に検出波長 [nm]（CCD の各ピクセル）
    以降の行   : 先頭列が時刻、その後に各ピクセルのカウント値（1行 = 1フレーム）
    見出しの前に測定条件などの行があっても読み飛ばす。
    励起波長の順に並んでいて、同じ励起波長を複数回測った場合はその回数分の行が連続する
    （例: 400–600 nm を 5 nm 刻みで各 5 回 → 41 × 5 = 205 行、各 1 回なら 41 行）

測定回数（同じ励起波長を何回測ったか）は、行数と励起波長の範囲から自動で決まる。

■ 複数回測定（2回以上）のとき
    同じ励起波長の n 回分を、同じ検出ピクセルごとに比べる。
    n 回の中央値から大きく飛び出している値を宇宙線とみなし、
    その値を「飛び出していない残りの回の平均」で置き換える。
    （スパイクが1回分だけなら、ちょうど「他 n-1 回の平均」になる）
    基準はショットノイズを考慮した
        |値 - 中央値| > threshold × σ,   σ = sqrt(read_noise² + gain × 中央値)
    で、σ のパラメータはデータ自身から自動推定する。
    スパイクの両隣で grow_threshold × σ を超えている点も一緒に置き換える。
    フレームの 30% 以上が外れていたら、そのフレームは丸ごと置き換える。

■ 1回測定のとき（比べる相手がいないので、スペクトルの形と隣の励起波長で判定）
    次の2つを両方満たす点を宇宙線とみなす。
      (a) 同じスペクトルの中で、前後5ピクセルの中央値より threshold × σ 以上とがっている
      (b) 隣の励起波長（前後の行）の同じピクセルより threshold × σ 以上大きい
    散乱光のピークは幅が広くなめらかなので (a) に引っかからず、
    発光ピークは隣の励起波長でも同じ位置に出るので (b) に引っかからない。
    宇宙線は幅が数〜十数ピクセルあることがあるので、見つけた点から左右に
    最大 3 ピクセルずつ、(b) で grow_threshold × σ を超える点まで広げる。
    置き換える値は、そのスペクトル内で両側の正常な点を直線でつないだ値。

使い方:
    python remove_cosmic_rays.py Test_2.txt
    python remove_cosmic_rays.py Test_2.txt --ex-start 400 --ex-end 600 --ex-step 5 --plot

出力（入力ファイルと同じフォルダに作成）:
    <名前>_cleaned.txt   : 除去後のデータ（入力と同じ形式、全フレーム）
    <名前>_averaged.txt  : 除去後に各励起波長で平均したスペクトル（1行 = 1励起波長）
    <名前>_spikes.csv    : 置き換えたピクセルの一覧（フレーム, 励起波長, 検出波長, 元の値, 置換後の値）
    <名前>_check.png     : 除去前後の比較図（--plot を付けたとき）
"""

import argparse
import codecs
import re
import sys
from pathlib import Path

import numpy as np

# ---------------------------------------------------------------- 読み込み


def _decode(raw):
    """UTF-8 / UTF-16 / BOM 付き / Shift_JIS のどれでも読めるように文字列にする。"""
    if raw.startswith(codecs.BOM_UTF16_LE):
        return raw.decode("utf-16-le")[1:]
    if raw.startswith(codecs.BOM_UTF16_BE):
        return raw.decode("utf-16-be")[1:]
    head = raw[:2000]
    z0, z1 = head[0::2].count(0), head[1::2].count(0)
    if z1 > 100 and z0 < 5:
        return raw.decode("utf-16-le")
    if z0 > 100 and z1 < 5:
        return raw.decode("utf-16-be")
    try:
        return raw.decode("utf-8-sig")
    except UnicodeDecodeError:
        return raw.decode("cp932", errors="replace")


def _is_num(s):
    try:
        float(s)
        return s.strip() != ""
    except ValueError:
        return False


def load_data(path):
    """データを読み込み、(検出波長, 時刻, カウント[フレーム×ピクセル]) を返す。"""
    text = _decode(Path(path).read_bytes())
    lines = [(i + 1, ln) for i, ln in enumerate(re.split(r"\r\n|\r|\n", text)) if ln.strip()]
    if len(lines) < 2:
        sys.exit("データ行がありません")

    sample = lines[min(1, len(lines) - 1)][1]
    if "\t" in sample:
        split = lambda l: [s.strip() for s in l.split("\t")]
    elif "," in sample:
        split = lambda l: [s.strip() for s in l.split(",")]
    elif ";" in sample:
        split = lambda l: [s.strip() for s in l.split(";")]
    else:
        split = lambda l: l.split()

    # 「数値が2つ以上ある行」が2行続く最初の位置を見出し行とする
    n_num = lambda l: sum(_is_num(s) for s in split(l))
    h = 0
    while h < len(lines) - 1 and not (n_num(lines[h][1]) >= 2 and n_num(lines[h + 1][1]) >= 2):
        h += 1

    header = split(lines[h][1])
    if header and header[-1] == "":
        header.pop()
    first = [s for s in split(lines[h + 1][1]) if s != ""]
    wl_cells = header if len(header) == len(first) - 1 else header[1:]
    for j, s in enumerate(wl_cells):
        if not _is_num(s):
            sys.exit(f"{lines[h][0]} 行目（検出波長の見出し）の {j + 2} 列目「{s[:30]}」が数値ではありません")
    wavelengths = np.array([float(s) for s in wl_cells])
    n_pix = wavelengths.size
    if n_pix < 2:
        sys.exit(f"見出し行の検出波長が {n_pix} 個しかありません。2列だけのファイルには対応していません")

    rows = []
    for no, ln in lines[h + 1:]:
        cells = split(ln)
        if cells and cells[-1] == "":
            cells.pop()
        if len(cells) != n_pix + 1:
            sys.exit(f"{no} 行目の列数が合いません（見出し {n_pix} ピクセル, この行 {len(cells) - 1} 列）")
        for j, s in enumerate(cells):
            if not _is_num(s):
                sys.exit(f"{no} 行目の {j + 1} 列目「{s[:30]}」が数値ではありません")
        rows.append([float(s) for s in cells])
    data = np.array(rows)
    return wavelengths, data[:, 0], data[:, 1:], h


# ---------------------------------------------------------------- ノイズの推定


def estimate_noise(level, resid):
    """
    「その場所の信号レベル」と「そこからのずれ」の組から、
    σ² = read² + gain×信号 の read と gain を推定する。
    """
    level, resid = level.ravel(), resid.ravel()
    # 信号レベルごとに区切って、MAD（外れ値に強いばらつき指標）で σ を求める
    edges = np.quantile(level, np.linspace(0, 1, 21))
    xs, vs = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        sel = (level >= lo) & (level <= hi)
        if sel.sum() < 200:
            continue
        r = resid[sel]
        r = r[r != 0]  # 中央値そのもの（残差0）は除外
        if r.size < 100:
            continue
        sigma = 1.4826 * np.median(np.abs(r))
        xs.append(np.median(level[sel]))
        vs.append(sigma**2)
    if len(xs) < 2:
        return 3.0, 0.2  # データが少なすぎるときの保険
    xs, vs = np.array(xs), np.array(vs)
    if np.ptp(xs) > 0:
        gain, read2 = np.polyfit(xs, vs, 1)  # σ² = gain × 信号 + read²
    else:  # 信号レベルが1種類しかないときは傾き 0
        gain, read2 = 0.0, float(vs.mean())
    gain = max(gain, 1e-3)
    read2 = max(read2, 1.0)
    return float(np.sqrt(read2)), float(gain)


# ---------------------------------------------------------------- 複数回測定


def remove_cosmic_rays(counts, n_repeat=5, threshold=8.0, grow_threshold=4.0,
                       read_noise=None, gain=None, bad_frame_fraction=0.3):
    """
    同じ励起波長の繰り返し測定どうしを比べて宇宙線を除去する。
    除去後のカウント、置き換えた位置のマスク、情報の辞書を返す。
    """
    n_frames, n_pix = counts.shape
    groups = counts.reshape(-1, n_repeat, n_pix).astype(float)
    med = np.median(groups, axis=1, keepdims=True)

    if read_noise is None or gain is None:
        est_read, est_gain = estimate_noise(np.broadcast_to(med, groups.shape), groups - med)
        read_noise = est_read if read_noise is None else read_noise
        gain = est_gain if gain is None else gain

    sigma = np.sqrt(read_noise**2 + gain * np.clip(med, 0, None))
    z = (groups - med) / sigma

    # 1) はっきり飛び出している点
    mask = np.abs(z) > threshold
    # 2) その両隣で、やや大きく外れている点も含める（宇宙線のすそ）
    near = np.zeros_like(mask)
    near[..., 1:] |= mask[..., :-1]
    near[..., :-1] |= mask[..., 1:]
    mask |= near & (np.abs(z) > grow_threshold)

    # 3) フレーム全体がおかしい場合（例: 1枚目が飽和している）は丸ごと置き換え
    bad_frames = []
    frac = mask.mean(axis=2)
    for g, k in zip(*np.nonzero(frac > bad_frame_fraction)):
        mask[g, k, :] = True
        bad_frames.append(int(g * n_repeat + k))

    # 置き換え: 同じピクセルで「スパイクでない回」の平均
    good = ~mask
    n_good = good.sum(axis=1, keepdims=True)
    mean_good = np.where(n_good > 0,
                         (groups * good).sum(axis=1, keepdims=True) / np.maximum(n_good, 1),
                         med)  # 全回がスパイク判定なら中央値で代用
    cleaned = np.where(mask, np.broadcast_to(mean_good, groups.shape), groups)

    info = {"read_noise": read_noise, "gain": gain, "bad_frames": bad_frames}
    return cleaned.reshape(n_frames, n_pix), mask.reshape(n_frames, n_pix), info


# ---------------------------------------------------------------- 1回測定


def _median_filter_rows(a, width):
    """各行を、幅 width の移動中央値でならす（端は端の値を延長）。"""
    half = width // 2
    p = np.pad(a, ((0, 0), (half, half)), mode="edge")
    win = np.lib.stride_tricks.sliding_window_view(p, width, axis=1)
    return np.median(win, axis=2)


def remove_cosmic_rays_single(counts, threshold=8.0, grow_threshold=4.0, grow=3,
                              read_noise=None, gain=None):
    """
    各励起波長で1回ずつしか測っていないデータの宇宙線を除去する。
    スペクトル内で「とがっている」かつ「隣の励起波長より大きい」点を宇宙線とみなす。
    """
    y = counts.astype(float)
    n_frames, n_pix = y.shape
    if n_frames < 2:
        sys.exit("1回測定のときは、励起波長が2つ以上必要です")

    local = _median_filter_rows(y, 5)  # スペクトル内の局所的な値
    if read_noise is None or gain is None:
        est_read, est_gain = estimate_noise(local, y - local)
        read_noise = est_read if read_noise is None else read_noise
        gain = est_gain if gain is None else gain
    sigma = np.sqrt(read_noise**2 + gain * np.clip(local, 0, None))

    # 隣の励起波長（前後の行）。端の行は片側だけ使う
    prev_row = np.vstack([y[1:2], y[:-1]])
    next_row = np.vstack([y[1:], y[-2:-1]])
    neighbor = np.maximum(prev_row, next_row)

    z_sharp = (y - local) / sigma       # (a) スペクトル内でとがっている度合い
    z_cross = (y - neighbor) / sigma    # (b) 隣の励起波長より大きい度合い

    mask = (z_sharp > threshold) & (z_cross > threshold)
    for _ in range(grow):
        near = np.zeros_like(mask)
        near[:, 1:] |= mask[:, :-1]
        near[:, :-1] |= mask[:, 1:]
        new = mask | (near & (z_cross > grow_threshold))
        if (new == mask).all():
            break
        mask = new

    # 置き換え: 同じスペクトル内で、両側の正常な点を直線でつなぐ
    cleaned = y.copy()
    idx = np.arange(n_pix)
    for i in np.flatnonzero(mask.any(axis=1)):
        good = ~mask[i]
        cleaned[i, mask[i]] = np.interp(idx[mask[i]], idx[good], y[i, good])

    info = {"read_noise": read_noise, "gain": gain, "bad_frames": []}
    return cleaned, mask, info


# ---------------------------------------------------------------- 出力


def fmt(x):
    return f"{x:.6g}"


def save_table(path, first_header, col_header, first_col, values, decimals):
    with open(path, "w", encoding="utf-8", newline="") as f:
        f.write(first_header + "\t" + "\t".join(fmt(w) for w in col_header) + "\r\n")
        for t, row in zip(first_col, values):
            f.write(fmt(t) + "\t" + "\t".join(f"{v:.{decimals}f}" for v in row) + "\r\n")


def make_plot(path, wl, raw, cleaned, mask, ex, n_repeat):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    n_groups = raw.shape[0] // n_repeat
    spikes_per_group = mask.reshape(n_groups, -1).sum(axis=1)
    # スパイクの多かった励起波長を3つ選んで表示
    picks = [g for g in np.argsort(spikes_per_group)[::-1][:3] if spikes_per_group[g] > 0] or [0]

    fig, axes = plt.subplots(len(picks), 2, figsize=(13, 3.6 * len(picks)), squeeze=False)
    for row, g in zip(axes, sorted(picks)):
        sl = slice(g * n_repeat, (g + 1) * n_repeat)
        for k in range(n_repeat):
            row[0].plot(wl, raw[sl][k], lw=0.8, label=f"#{k + 1}")
            row[1].plot(wl, cleaned[sl][k], lw=0.8, label=f"#{k + 1}")
        # 縦軸は除去後のデータに合わせる（スパイクが画面外に飛び出してもOK）
        top = cleaned[sl].max() * 1.15
        bottom = min(0, cleaned[sl].min())
        for ax, title in zip(row, ["before", "after"]):
            ax.set_ylim(bottom, top)
            ax.set_title(f"Ex {ex[g]:g} nm  ({title})")
            ax.set_xlabel("Emission wavelength [nm]")
            ax.set_ylabel("Counts")
            ax.legend(fontsize=7, ncol=5)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


# ---------------------------------------------------------------- メイン


def main():
    p = argparse.ArgumentParser(description="CCD データの宇宙線除去")
    p.add_argument("input", help="入力ファイル（.txt）")
    p.add_argument("--ex-start", type=float, default=400, help="最初の励起波長 nm（既定: 400）")
    p.add_argument("--ex-end", type=float, default=600, help="最後の励起波長 nm（既定: 600）")
    p.add_argument("--ex-step", type=float, default=5, help="励起波長の刻み nm（既定: 5）")
    p.add_argument("--n-repeat", type=int, default=None,
                   help="同じ励起波長の測定回数（省略時は行数と励起波長の範囲から自動）")
    p.add_argument("--threshold", type=float, default=8.0, help="スパイク判定の閾値 [σ]（既定: 8）")
    p.add_argument("--grow-threshold", type=float, default=4.0, help="スパイク周辺の判定閾値 [σ]（既定: 4）")
    p.add_argument("--read-noise", type=float, default=None, help="読み出しノイズ [counts]（省略時は自動推定）")
    p.add_argument("--gain", type=float, default=None, help="σ² = read² + gain×信号 の gain（省略時は自動推定）")
    p.add_argument("--plot", action="store_true", help="除去前後の比較図を PNG で保存")
    p.add_argument("--outdir", default=None, help="出力先フォルダ（省略時は入力と同じ場所）")
    args = p.parse_args()

    src = Path(args.input)
    outdir = Path(args.outdir) if args.outdir else src.parent
    outdir.mkdir(parents=True, exist_ok=True)
    stem = src.stem

    wl, time, raw, skipped = load_data(src)
    n_frames = raw.shape[0]
    n_ex = int(round((args.ex_end - args.ex_start) / args.ex_step)) + 1
    if args.n_repeat is None:
        if n_frames % n_ex:
            sys.exit(f"行数 {n_frames} が励起波長の数 {n_ex}（{args.ex_start:g}–{args.ex_end:g} nm, "
                     f"{args.ex_step:g} nm 刻み）で割り切れません。--ex-start/--ex-end/--ex-step を確認してください")
        n_repeat = n_frames // n_ex
    else:
        n_repeat = args.n_repeat
        if n_frames % n_repeat:
            sys.exit(f"行数 {n_frames} が測定回数 {n_repeat} で割り切れません")
    n_groups = n_frames // n_repeat
    ex = args.ex_start + args.ex_step * np.arange(n_groups)

    if skipped:
        print(f"先頭の {skipped} 行（測定条件など）を読み飛ばしました")
    print(f"読み込み: {n_frames} フレーム × {raw.shape[1]} ピクセル "
          f"（検出 {wl[0]:.1f}–{wl[-1]:.1f} nm）")
    print(f"励起波長: {ex[0]:g}–{ex[-1]:g} nm, {args.ex_step:g} nm 刻み, 各 {n_repeat} 回 → {n_groups} 条件")

    if n_repeat >= 2:
        print("方法: 同じ励起波長の繰り返し測定どうしを比較")
        cleaned, mask, info = remove_cosmic_rays(
            raw, n_repeat=n_repeat, threshold=args.threshold, grow_threshold=args.grow_threshold,
            read_noise=args.read_noise, gain=args.gain)
    else:
        print("方法: 1回測定のため、スペクトルの形と隣の励起波長で判定")
        cleaned, mask, info = remove_cosmic_rays_single(
            raw, threshold=args.threshold, grow_threshold=args.grow_threshold,
            read_noise=args.read_noise, gain=args.gain)

    print(f"ノイズモデル: σ = sqrt({info['read_noise']:.2f}² + {info['gain']:.3f} × 信号)")
    print(f"置き換えたピクセル: {mask.sum()} 個（全体の {100 * mask.mean():.2f} %）")
    for fr in info["bad_frames"]:
        g, k = divmod(fr, n_repeat)
        print(f"  ※ 第 {fr + 1} フレーム（Ex {ex[g]:g} nm の {k + 1} 回目）はフレーム全体が異常だったため、"
              f"他の回の平均で丸ごと置き換えました")

    save_table(outdir / f"{stem}_cleaned.txt", "", wl, time, cleaned, decimals=1)
    avg = cleaned.reshape(n_groups, n_repeat, -1).mean(axis=1)
    save_table(outdir / f"{stem}_averaged.txt", "Ex\\Em", wl, ex, avg, decimals=2)
    with open(outdir / f"{stem}_spikes.csv", "w", encoding="utf-8") as f:
        f.write("frame,repeat,excitation_nm,emission_nm,original,replaced\n")
        for fr, px in zip(*np.nonzero(mask)):
            g, k = divmod(fr, n_repeat)
            f.write(f"{fr + 1},{k + 1},{ex[g]:g},{wl[px]:.3f},{raw[fr, px]:g},{cleaned[fr, px]:.1f}\n")

    print("\n出力:")
    for suffix in ["_cleaned.txt", "_averaged.txt", "_spikes.csv"]:
        print(f"  {outdir / (stem + suffix)}")
    if args.plot:
        make_plot(outdir / f"{stem}_check.png", wl, raw, cleaned, mask, ex, n_repeat)
        print(f"  {outdir / (stem + '_check.png')}")


if __name__ == "__main__":
    main()
