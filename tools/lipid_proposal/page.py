"""One page for a human reader, made from local packs: one section per family.

  python tools/lipid_proposal/page.py --packs FOLDER --notes notes.tsv --to page.html [--title TEXT]

notes.tsv: pack_id, group, heading, note. The order of the rows is the order of the page; a pack without a row is left out. The page is one file and loads nothing.
Its text is Japanese: the reader is a Japanese lipid mass spectrometrist. The program draws and counts; it names no structure."""
from __future__ import annotations

import argparse
import html
import math
import os
import sys

if __package__ in (None, ""):
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from lipid_proposal import files  # noqa: E402

SHOWN_MEMBERS, SHOWN_LABELS, SHOWN_FORMULAS = 8, 5, 6
KIND = {"K": ("constant", "動かないイオン"), "C": ("chain", "1本の鎖と動くイオン"), "W": ("whole", "分子全体と動くイオン(一定のニュートラルロス)"), "": ("rest", "その他")}
RAMP = ["#84b9f3", "#519ced", "#257de0", "#1757ac", "#0e3d7e", "#0a2a57"]          # one hue, light to dark: number of double bonds
STATUS = {"not tested": "ブランクなし(未検査)", "above blank": "ブランクより十分高い", "at blank level": "ブランクと同じ水準", "mixed": "一部がブランク水準"}
ION = {"acylium": "アシリウム", "acyl glycerol": "アシルグリセロール", "loss of fatty acid": "脂肪酸の脱離", "loss of ketene": "ケテンの脱離", "loss of fatty acid + NH3": "脂肪酸 + NH3 の脱離",
       "sphingoid base - 2 H2O": "スフィンゴイド塩基 - 2 H2O", "carboxylate": "カルボキシラート"}
CSS = """
:root{color-scheme:light;--ink:#191919;--soft:#555;--line:#191919;--grid:#e6e6e6;--constant:#257de0;--chain:#f47230;--whole:#00b894;--rest:#a9a9a9}
*{box-sizing:border-box}
body{margin:0;background:#fff;color:var(--ink);font:17px/1.65 Arial,"Yu Gothic","Meiryo",sans-serif}
main{max-width:1120px;margin:0 auto;padding:28px 24px 80px}
h1{font-size:30px;line-height:1.3;margin:0 0 10px}h2{font-size:25px;margin:56px 0 8px;padding-top:14px;border-top:3px solid var(--ink)}h3{font-size:21px;margin:44px 0 6px}h4{font-size:17px;margin:24px 0 6px}
p{margin:6px 0 10px}.soft{color:var(--soft)}
.note{border-left:5px solid var(--ink);padding:6px 14px;margin:10px 0;background:#f6f6f6}
.facts{display:grid;grid-template-columns:repeat(auto-fit,minmax(180px,1fr));gap:4px 22px;margin:10px 0 6px;padding:0}
.facts div{border-top:1px solid #ccc;padding:5px 0}.facts b{display:block;font-size:14px;font-weight:400;color:var(--soft)}
.key{display:flex;flex-wrap:wrap;gap:4px 22px;margin:8px 0;font-size:16px}.key span::before{content:"";display:inline-block;width:16px;height:16px;border-radius:3px;margin-right:7px;vertical-align:-2px;background:var(--c)}
.wide{overflow-x:auto}svg{display:block;font-family:Arial,sans-serif}svg text{fill:var(--ink)}
table{border-collapse:collapse;font-size:16px;margin:6px 0 10px}th,td{border-bottom:1px solid #ddd;padding:5px 14px 5px 0;text-align:left;vertical-align:top}th{border-bottom:2px solid var(--ink);font-weight:700;white-space:nowrap}
td.n{font-variant-numeric:tabular-nums;white-space:nowrap}
.dot::before{content:"";display:inline-block;width:13px;height:13px;border-radius:3px;margin-right:7px;vertical-align:-1px;background:var(--c)}
details{margin:6px 0}summary{cursor:pointer}a{color:#1757ac}
@media print{details{display:none}section{break-inside:avoid-page}}
"""


def esc(x):
    return html.escape(str(x), quote=True)


def num(x, digits):
    return "" if x is None else f"{x:.{digits}f}"


def signed(n):
    return "+%d" % n if n > 0 else "\u2212%d" % -n if n < 0 else "0"


def ticks(low, high, most=7):
    """Round numbers inside [low, high]."""
    span = max(high - low, 1e-9)
    step = 10 ** math.floor(math.log10(span / most))
    step = next(step * k for k in (1, 2, 2.5, 5, 10, 20) if span / (step * k) <= most)
    a = math.ceil(low / step - 1e-9)
    return [round(a * step + i * step, 6) for i in range(int(math.floor((high + 1e-9) / step)) - a + 1)]


def _plain(v):
    return f"{v:g}"


def chosen(members, n=SHOWN_MEMBERS):
    """At most n members, spread over the masses; between them the one with more spectra."""
    if len(members) <= n:
        return members
    out = []
    for i in range(n):
        part = members[round(i * len(members) / n):round((i + 1) * len(members) / n)]
        out.append(max(part, key=lambda m: (m["ms2"]["spectra_used"], -m["precursor_mz"])))
    return out


def composition(m):
    return f"C {signed(m['c'])}, DB {signed(m['db'])}" if m["c"] or m["db"] else "基準(最も軽い)"


def msms(series):
    """Stacked consensus MS/MS of the members on one m/z axis."""
    ms = chosen(series["members"])
    W, left, right, h, gap, top, bottom = 1060, 214, 20, 78, 22, 14, 58
    high = max(m["precursor_mz"] for m in ms)
    low = min((i["mz"] for m in ms for i in m["ms2"]["ions"]), default=50.0)
    low, high = math.floor((low - 10) / 50) * 50, math.ceil((high + 10) / 50) * 50
    X = lambda v: left + (v - low) / (high - low) * (W - left - right)  # noqa: E731
    H = top + len(ms) * (h + gap) + bottom
    s = [f'<svg viewBox="0 0 {W} {H}" width="{W}" height="{H}" role="img" aria-label="構成員の MS/MS">']
    for n, m in enumerate(ms):
        base = top + n * (h + gap) + h + 12
        s.append(f'<line x1="{left}" y1="{base}" x2="{W - right}" y2="{base}" stroke="#191919" stroke-width="1.5"/><line x1="{left}" y1="{base - h}" x2="{left}" y2="{base}" stroke="#191919" stroke-width="1.5"/>')
        s.append(f'<text x="0" y="{base - h + 18}" font-size="17" font-weight="700">{esc(composition(m))}</text><text x="0" y="{base - h + 40}" font-size="16">m/z {m["precursor_mz"]:.4f}</text>'
                 f'<text x="0" y="{base - h + 61}" font-size="15">{m["ms2"]["spectra_used"]} スペクトル</text>')
        s.append(f'<text x="{left - 6}" y="{base - h + 12}" font-size="13" text-anchor="end">100</text><text x="{left - 6}" y="{base}" font-size="13" text-anchor="end">0</text>')
        px = X(m["precursor_mz"])
        s.append(f'<path d="M{px - 5:.1f} {base - 13} h10 l-5 11 z" fill="#191919"><title>プリカーサー m/z {m["precursor_mz"]:.4f}</title></path>')
        ions = sorted(m["ms2"]["ions"], key=lambda i: (i.get("track", "")[:1] != "", i["intensity"]))
        for i in ions:
            k = KIND[i.get("track", "")[:1]]
            x, y = X(i["mz"]), base - i["intensity"] * h
            tip = f'm/z {i["mz"]:.4f}、ロス {i["loss"]:.4f}、強度 {i["intensity"] * 100:.0f} %、{k[1]}{" " + i["track"] if "track" in i else ""}、スペクトルの {i["share"] * 100:.0f} %、{i["studies"]} 研究'
            s.append(f'<g><line x1="{x:.1f}" y1="{base}" x2="{x:.1f}" y2="{y:.1f}" stroke="var(--{k[0]})" stroke-width="2.4"/><rect x="{x - 4:.1f}" y="{base - h}" width="8" height="{h}" fill="transparent"/><title>{esc(tip)}</title></g>')
        placed = []
        for i in sorted(m["ms2"]["ions"], key=lambda i: -i["intensity"]):
            x, y = X(i["mz"]), max(base - h + 2, base - i["intensity"] * h) - 3
            text = f'{i["mz"]:.3f}'
            anchor = "start" if x < left + 30 else "end" if x > W - right - 30 else "middle"
            a = x - {"start": 0, "middle": 30, "end": 60}[anchor]
            # a label stands above its own peak only when no higher peak or other label is in the way
            blocked = any(abs(X(j["mz"]) - (a + 30)) < 32 and j is not i and base - j["intensity"] * h < y for j in m["ms2"]["ions"])
            if len(placed) < SHOWN_LABELS and i["intensity"] >= 0.05 and not blocked and all(abs(a - b) > 64 for b in placed) and abs(a + 30 - px) > 36:
                s.append(f'<text x="{x:.1f}" y="{y:.1f}" font-size="14" text-anchor="{anchor}">{text}</text>')
                placed.append(a)
    y = H - bottom + 14
    for v in ticks(low, high, 10):
        s.append(f'<line x1="{X(v):.1f}" y1="{y - 24}" x2="{X(v):.1f}" y2="{y - 18}" stroke="#191919" stroke-width="1.5"/><text x="{X(v):.1f}" y="{y}" font-size="15" text-anchor="middle">{_plain(v)}</text>')
    s.append(f'<text x="{(left + W - right) / 2}" y="{y + 26}" font-size="17" text-anchor="middle">m/z(縦軸: 最強フラグメントに対する強度 %)</text></svg>')
    more = len(series["members"]) - len(ms)
    return "".join(s) + (f'<p class="soft">{len(series["members"])} 組成のうち {len(ms)} を表示(質量の範囲に均等に選択)。残りは下の表。</p>' if more else "")


def retention(series):
    r = series["retention"]
    if "example" not in r:
        return "<p>4組成以上を含むランがない(HILIC を除く)。保持時間の回帰はできない。</p>"
    pts = r["example"]["points"]
    W, H, left, right, top, bottom = 620, 400, 78, 110, 18, 62
    xs, ys = [p["c"] for p in pts], [p["rt"] for p in pts]
    pad = max((max(ys) - min(ys)) * 0.08, 0.05)
    x0, x1, y0, y1 = min(xs) - 0.6, max(xs) + 0.6, min(ys) - pad, max(ys) + pad
    X, Y = lambda v: left + (v - x0) / (x1 - x0) * (W - left - right), lambda v: H - bottom - (v - y0) / (y1 - y0) * (H - top - bottom)  # noqa: E731
    levels = sorted({p["db"] for p in pts})
    tone = {d: RAMP[min(len(RAMP) - 1, round(i * (len(RAMP) - 1) / max(1, len(levels) - 1)))] if len(levels) > 1 else RAMP[2] for i, d in enumerate(levels)}
    s = [f'<svg viewBox="0 0 {W} {H}" width="{W}" height="{H}" role="img" aria-label="保持時間と炭素数">']
    for v in ticks(y0, y1, 6):
        s.append(f'<line x1="{left}" y1="{Y(v):.1f}" x2="{W - right}" y2="{Y(v):.1f}" stroke="#e6e6e6"/><text x="{left - 9}" y="{Y(v) + 5:.1f}" font-size="16" text-anchor="end">{_plain(v)}</text>')
    for v in [t for t in ticks(min(xs), max(xs), 9) if t == int(t)]:
        s.append(f'<line x1="{X(v):.1f}" y1="{H - bottom}" x2="{X(v):.1f}" y2="{H - bottom + 6}" stroke="#191919" stroke-width="1.5"/><text x="{X(v):.1f}" y="{H - bottom + 24}" font-size="16" text-anchor="middle">{signed(int(v))}</text>')
    s.append(f'<path d="M{left} {top} V{H - bottom} H{W - right}" fill="none" stroke="#191919" stroke-width="1.5"/>')
    ends = []
    for d in levels:
        q = sorted((p for p in pts if p["db"] == d), key=lambda p: (p["c"], p["rt"]))
        if len(q) > 1:
            line = " ".join("%.1f,%.1f" % (X(p["c"]), Y(p["rt"])) for p in q)
            s.append(f'<polyline points="{line}" fill="none" stroke="{tone[d]}" stroke-width="2"/>')
        for p in q:
            s.append(f'<circle cx="{X(p["c"]):.1f}" cy="{Y(p["rt"]):.1f}" r="5.5" fill="{tone[d]}" stroke="#fff" stroke-width="2"><title>C{signed(p["c"])} DB{signed(p["db"])}、{p["rt"]:.2f} 分</title></circle>')
        ends.append([Y(q[-1]["rt"]), X(q[-1]["c"]), d])
    # labels at the right edge, moved apart, with a thin leader to the last point of the line
    ends.sort()
    want = [e[0] for e in ends]
    for i in range(1, len(want)):
        want[i] = max(want[i], want[i - 1] + 19)
    over = max(0, want[-1] - (H - bottom)) if want else 0
    want = [w - over for w in want]
    for w, (y, x, d) in zip(want, ends):
        s.append(f'<line x1="{x + 8:.1f}" y1="{y:.1f}" x2="{W - right + 14}" y2="{w:.1f}" stroke="#bbb"/><text x="{W - right + 18}" y="{w + 5:.1f}" font-size="16">DB {signed(d)}</text>')
    s.append(f'<text x="{(left + W - right) / 2}" y="{H - 8}" font-size="17" text-anchor="middle">炭素数の差</text><text transform="translate(20 {(top + H - bottom) / 2}) rotate(-90)" font-size="17" text-anchor="middle">保持時間(分)</text></svg>')
    t = [f"図は1つのラン({len(pts)} 組成)。"]
    c, d, q, r2 = (r.get(k) for k in ("minutes_per_carbon", "minutes_per_double_bond", "carbons_per_double_bond", "r2"))
    t.append(f"回帰できたのは {r['runs']} ラン。炭素1個あたり {c['median']:.2f} 分({c['low']:.2f} から {c['high']:.2f})、{r['runs_where_longer_is_later']}/{r['runs']} ランで長いほど遅い。" if c else "")
    t.append(f"二重結合1個あたり {d['median']:.2f} 分({r['runs_where_unsaturated_is_earlier']}/{d['runs']} ランで早くなる)、炭素 {q['median']:.1f} 個分。" if d else "二重結合の効果は求められない。")
    t.append(f"R² の中央値 {r2['median']:.3f}。" if r2 else "")
    return "".join(s) + "<p>" + "".join(t) + "</p>"


def chain_text(c):
    by = {}
    for x in c:
        by.setdefault(x["type"], []).append(x["chain"])
    return "、".join(f"{ION[k]} {', '.join(v)}" for k, v in by.items())


def formula_text(f):
    if not f["count"]:
        return "該当なし"
    near = sorted(f["list"], key=lambda x: (abs(x["error_mda"]), x["formula"]))
    t = f'{f["count"]} 候補(±{f["tolerance_mda"]:.1f} mDa)'
    every = ", ".join(f'{x["formula"]} ({x["error_mda"]:+.1f})' for x in sorted(f["list"], key=lambda x: x["formula"]))
    if f["count"] <= SHOWN_FORMULAS:
        return f"{t}: {esc(every)}"
    return f'{t}。質量の近い順に {esc(", ".join(x["formula"] for x in near[:SHOWN_FORMULAS]))} ほか<details><summary>すべて(差 mDa)</summary>{esc(every)}{"" if f["complete"] else " …"}</details>'


def ion_table(series):
    n = len(series["members"])
    rows = []
    for x in series["constant"]:
        rows.append(f'<tr><td class="n"><span class="dot" style="--c:var(--constant)">{x["id"]}</span></td><td class="n">m/z {x["mz"]:.4f}</td><td class="n">{len(x["members"])}/{n}</td><td class="n">{x["intensity"] * 100:.0f} %</td><td>{formula_text(x["formulas"])}'
                    + (f'<br>鎖なら: {esc(chain_text(x["chains"]))}' if x["chains"] else "") + "</td></tr>")
    for x in series["whole"]:
        rows.append(f'<tr><td class="n"><span class="dot" style="--c:var(--whole)">{x["id"]}</span></td><td class="n">ロス {x["loss"]:.4f}</td><td class="n">{len(x["members"])}/{n}</td><td class="n">{x["intensity"] * 100:.0f} %</td><td>'
                    + (f'ありふれたロス: {esc(", ".join(x["small_loss"]))}<br>' if x["small_loss"] else "") + formula_text(x["formulas"]) + (f'<br>鎖なら: {esc(chain_text(x["chains"]))}' if x["chains"] else "") + "</td></tr>")
    for x in series["one_chain"]:
        at = "<br>".join(f'm/z {p["mz"]:.4f}({len(p["members"])} 組成){" " + esc(chain_text(p["chains"])) if p["chains"] else ""}' for p in x["positions"])
        fits = ("合う型: " + esc("、".join(f'{ION[k["type"]]}(イオンの {k["share_of_ions"] * 100:.0f} %)' for k in x["chain_types"]))) if x["chain_types"] else "半数以上のイオンに合う鎖の型はない"
        rows.append(f'<tr><td class="n"><span class="dot" style="--c:var(--chain)">{x["id"]}</span></td><td class="n">{len(x["positions"])} 位置</td><td class="n">{len(x["members"])}/{n}</td><td class="n">{x["intensity"] * 100:.0f} %</td><td>{fits}<br>{at}</td></tr>')
    c = series["chain_ions"]
    out = '<div class="wide"><table><tr><th>記号</th><th>イオン</th><th>組成</th><th>強度</th><th>質量だけからの候補(選んでいない)</th></tr>' + "".join(rows) + "</table></div>" if rows else "<p>6割以上の組成に共通するイオンはない。</p>"
    b = series["one_chain_by_chance"]
    out += f'<p>「1本の鎖と動くイオン」の組: {len(series["one_chain"])}。質量の格子をずらした偶然の水準: 平均 {b["tracks"]:.1f}、最大 {b["tracks_highest"]}。</p>'
    return out + f'<p>脂肪鎖のイオン(5 % 以上)を持つ組成: {c["share_of_members"] * 100:.0f} %。質量をずらした偶然の水準: 平均 {c["by_chance"] * 100:.0f} %、最大 {c["by_chance_highest"] * 100:.0f} %。</p>'


def member_table(series):
    rows = []
    for m in series["members"]:
        b, i = m["blank"], m["isotopes"]
        by = {}
        for x in series["chain_ions"]["ions"]:
            if x["member"] == m["id"]:
                for c in x["candidates"]:
                    by.setdefault(c["type"], []).append(c["chain"])
        rows.append(f'<tr><td class="n">{esc(composition(m))}</td><td class="n">{m["precursor_mz"]:.4f}</td><td class="n">{num(m["rt_median"], 2)}</td><td class="n">{m["spectra"]}</td><td class="n">{m["studies"]}</td>'
                    f'<td class="n">{num(i["m1"] * 100, 0) + " %" if i and i["m1"] is not None else ""}</td><td class="n">{m["charge"]["spectra_with_a_sign_of_more_than_one"]}/{m["charge"]["spectra"]}</td>'
                    f'<td>{STATUS[b["status"]]}{"(中央値 " + num(b["median_ratio"], 2) + ")" if b["median_ratio"] is not None else ""}</td><td>{esc("; ".join(ION[k] + " " + ", ".join(dict.fromkeys(v)) for k, v in by.items()))}</td></tr>')
    return ('<details><summary>全組成の表</summary><div class="wide"><table><tr><th>組成</th><th>m/z</th><th>RT 中央値</th><th>スペクトル</th><th>研究</th><th>M+1</th><th>多価の兆候</th><th>ブランク</th><th>鎖の候補(5 % 以上)</th></tr>'
            + "".join(rows) + "</table></div></details>")


def ion_form(series):
    f = series["ion_form"]
    t = []
    for x in f["partners"][:6]:
        pairs = "、".join(f"{a}(相手 {b})" for a, b in x["this_and_partner"][:4]) + (" ほか" if len(x["this_and_partner"]) > 4 else "")
        t.append(f'<li>差 {x["difference"]:+.4f}: {x["members"]} 組成、{x["runs"]} ラン(偶然の水準 {x["members_by_chance"]:.1f} 組成)。{esc(pairs)}</li>')
    given = "、".join(f'{x["form"]} {x["spectra"]}' for x in f["given_by_msdial"][:5])
    head = f'<p>相手イオン(同じランで共溶出し、強度の変動も一致)を調べられたのは {f["spectra_with_a_partner_test"]}/{f["spectra"]} スペクトル。' + ("" if t else "3組成以上で見つかった相手イオンはない。") + "</p>"
    return head + (f"<ul>{''.join(t)}</ul>" if t else "") + f'<p class="soft">MS-DIAL が名前のないスペクトルに付けた形: {esc(given or "なし")}(何も分からないときも [M+H]+ / [M-H]- と書く)</p>'


MASSES = {"reliable": "信頼できる", "shifted": "ずれている(式の限界を超えるランが多く、フラグメントの式は確かめられない)", "not measured": "測れていない"}


def masses(series):
    q, k = series["ms2_masses"], sum(2 * m["two_below"]["looks_like_m2"] >= m["two_below"]["spectra"] for m in series["members"])
    ppm = f'。誤差の中央値 {q["median_ppm"]:+.1f} ppm({q["low_ppm"]:+.1f} から {q["high_ppm"]:+.1f})' if q["median_ppm"] is not None else ""
    return f'<p>MS/MS の質量: {MASSES[q["status"]]}。測れたラン {q["runs_measured"]}/{q["runs"]}、ずれたラン {q["runs_off"]}{ppm}。別イオンの M+2 に見える組成 {k}/{len(series["members"])}。</p>'


def words(rows, unit="研究", n=8):
    return "、".join(f'{esc(x["name"])} {x["studies"]}' for x in rows[:n]) + (f" ほか {len(rows) - n}" if len(rows) > n else "") if rows else "記載なし"


def section(p, heading, note):
    s = [f'<section id="{p["pack_id"]}"><h3>{esc(heading)}</h3>']
    if note:
        s.append(f'<p class="note">{esc(note)}</p>')
    f, step = p["family"], p.get("series_step")
    mz = [m["precursor_mz"] for x in p["series"] for m in x["members"]]
    facts = [("組成 / 系列", f'{f["members"]} / {f["series"]}'), ("研究 / スペクトル", f'{f["studies"]} / {f["spectra"]}'), ("m/z", f"{min(mz):.1f} から {max(mz):.1f}"),
             ("ブランク", f'{STATUS[p["blank"]["status"]]}(検査 {p["blank"]["members_tested"]}/{p["blank"]["members"]} 組成)')]
    if step and step["false_share"] is not None:
        facts.append(("順位 / バンド", f'{step["rank"]} / {step["band"]}'))
        facts.append(("このバンドの誤りの割合(低めの見積もり)", f'{step["false_share"] * 100:.0f} %({step["false_share_low"] * 100:.0f} から {step["false_share_high"] * 100:.0f} %)'))
    s.append('<div class="facts">' + "".join(f"<div><b>{a}</b>{b}</div>" for a, b in facts) + "</div>")
    for x in p["series"]:
        s.append(f'<h4>{x["id"]}: {"ポジティブ" if x["polarity"] > 0 else "ネガティブ"}、{x["compositions"]} 組成</h4><div class="wide">{msms(x)}</div><div class="wide">{retention(x)}</div>{ion_table(x)}{masses(x)}{ion_form(x)}{member_table(x)}')
    if p["relations"]:
        s.append("<h4>系列どうしの関係(共溶出し、質量差が一定)</h4><ul>" + "".join(f'<li>{r["a"]} と {r["b"]}: 差 {r["difference"]:+.4f}、{r["members"]}/{r["of"]} 組成、{r["runs"]} ラン。{esc("、".join(" と ".join(v) for v in r["forms"]) or "一般的なイオン形の差ではない")}</li>' for r in p["relations"]) + "</ul>")
    near = p.get("neighbours", [])
    s.append("<h4>名前のある近いスペクトル(規則 B)</h4>")
    if near:
        s.append('<div class="wide"><table><tr><th>クラス</th><th>根拠</th><th>組成</th><th>対の数</th><th>最大コサイン</th><th>言えること</th><th>例</th></tr>' + "".join(
            f'<tr><td>{esc(r["compound_class"])}</td><td>{"脂質ルール" if r["kind"] == "lipid_rule" else "ライブラリ"}</td><td class="n">{len(r["members"])}</td><td class="n">{r["pairs"]}</td><td class="n">{r["cosine"]:.2f}</td>'
            f'<td>{"同じクラス、または部分構造を共有" if r["supports"] != "grouping only" else "まとまりのみ"}</td><td>{esc(", ".join(r.get("names", [])[:3]))}</td></tr>' for r in near[:12]) + "</table></div>")
    else:
        s.append("<p>なし。</p>")
    if p.get("in_silico"):
        s.append("<details><summary>計算スペクトルとの一致(弱い証拠)</summary><ul>" + "".join(f'<li>{esc(r["name"])}({len(r["members"])} 組成)</li>' for r in p["in_silico"][:10]) + "</ul></details>")
    o = p["occurrence"]
    s.append(f'<h4>出現(研究数)</h4><table><tr><th>生物</th><td>{words(o["organisms"])}</td></tr><tr><th>試料</th><td>{words(o["sample_types"])}</td></tr><tr><th>分離</th><td>{words(o["chromatography"])}</td></tr><tr><th>装置</th><td>{words(o["makers"])}</td></tr>'
             f'<tr><th>衝突エネルギー</th><td>{words([dict(name="不明" if e["name"] == "not known" else e["name"].replace("lower end of a ramp", "ランプの下限").replace("several energies in one precursor window", "複数"), studies=e["studies"]) for e in o["energies"]])}</td></tr></table></section>')
    return "".join(s)


def page(packs, notes, title, lead):
    """packs: {pack id: pack}; notes: rows of notes.tsv."""
    rows = [n for n in notes if n["pack_id"] in packs]
    body, toc, group = [], [], None
    for n in rows:
        if n["group"] != group:
            group = n["group"]
            body.append(f"<h2>{esc(group)}</h2>")
            toc.append(f'<tr><th colspan="6">{esc(group)}</th></tr>')
        p = packs[n["pack_id"]]
        body.append(section(p, n["heading"], n["note"]))
        f = p["family"]
        polarity = {(1,): "ポジ", (-1,): "ネガ"}.get(tuple(f["polarities"]), "両方")
        toc.append(f'<tr><td><a href="#{p["pack_id"]}">{esc(n["heading"])}</a></td><td>{polarity}</td><td class="n">{f["members"]}</td><td class="n">{f["studies"]}</td><td>{STATUS[p["blank"]["status"]]}</td><td>{esc(n["note"])}</td></tr>')
    key = "".join(f'<span style="--c:var(--{a})">{b}</span>' for a, b in (KIND["K"], KIND["C"], KIND["W"], KIND[""]))
    return (f'<!DOCTYPE html>\n<html lang="ja"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>{esc(title)}</title><style>{CSS}</style></head><body><main><h1>{esc(title)}</h1>'
            + "".join(f"<p>{esc(x)}</p>" for x in lead) + f'<div class="key">{key}</div><h2>一覧</h2><div class="wide"><table><tr><th>ファミリー</th><th>極性</th><th>組成</th><th>研究</th><th>ブランク</th><th>メモ</th></tr>{"".join(toc)}</table></div>'
            + "".join(body) + "</main></body></html>\n")


LEAD = ["名前のない MS/MS の同族系列を、1ファミリーずつまとめた。構造は推定していない。読んで判断するための資料である。",
        "MS/MS は組成ごとのまとめで、半数以上のスペクトルに出るイオンだけを描いた。▼ はプリカーサー。イオンにカーソルを置くと値が出る。C と DB は最も軽い組成との差で、絶対値は分からない。",
        "組成式の候補は質量だけで出した全候補で、選んでいない。プリカーサーの組成式は使っていない。「動かないイオン」には、全員が共有する鎖のイオンも入る。"]


def main(argv=None):
    q = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    q.add_argument("--packs", required=True)
    q.add_argument("--notes", required=True)
    q.add_argument("--to", required=True)
    q.add_argument("--title", default="脂質らしいスペクトルのファミリー")
    a = q.parse_args(argv)
    notes = files.read_tsv(a.notes)
    packs = {}
    for n in notes:
        f = os.path.join(a.packs, n["pack_id"] + ".json")
        if os.path.exists(f):
            packs[n["pack_id"]] = files.read_json(f)
        else:
            print("no pack for", n["heading"])
    text = page(packs, notes, a.title, LEAD)
    files.write_text(text, a.to)
    print(len(packs), "families,", round(len(text.encode()) / 1e6, 1), "MB")
    return 0


if __name__ == "__main__":
    sys.exit(main())
