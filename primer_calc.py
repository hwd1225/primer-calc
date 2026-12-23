"""引子計算：Tm（最近鄰法）、二級結構 ΔG、產物 Tm、TaOpt；支援模板與環狀質體。

用法：
    # 無模板
    python primer_calc.py 正向引子 反向引子 [--product 產物序列]

    # 有模板：GenBank / FASTA / 純序列檔；GenBank 的 LOCUS 行會自動判斷環狀
    python primer_calc.py 正向引子 反向引子 -t plasmid.gbk
    python primer_calc.py 正向引子 反向引子 -t plasmid.gbk --linear    # 強制當線性
    python primer_calc.py 正向引子 反向引子 -t plasmid.fa --circular   # 強制當環狀

    python primer_calc.py --test
"""
import argparse
import math
import os
import random
import re
import sys

# SantaLucia 1998 最近鄰參數：(dH kcal/mol, dS cal/K/mol)
NN = {
    "AA": (-7.9, -22.2), "AT": (-7.2, -20.4), "TA": (-7.2, -21.3),
    "CA": (-8.5, -22.7), "GT": (-8.4, -22.4), "CT": (-7.8, -21.0),
    "GA": (-8.2, -22.2), "CG": (-10.6, -27.2), "GC": (-9.8, -24.4),
    "GG": (-8.0, -19.9),
}
_COMP = str.maketrans("ACGT", "TGCA")


def revcomp(s):
    return s.translate(_COMP)[::-1]


for _k in list(NN):                    # 補上互補二核苷酸（TT=AA、TG=CA ...）
    NN[revcomp(_k)] = NN[_k]

R = 1.987                              # cal/K/mol
CONC = 0.25e-9                         # 引子濃度 0.25 nM
MONO = 0.05                            # 單價離子 50 mM
MG = 0.0015                            # 游離 Mg2+ 1.5 mM
NA_EQ = MONO + 4 * math.sqrt(MG)       # Na+ 當量 204.92 mM
T_DG = 298.15                          # 計算 ΔG 的溫度 25 °C
VERIFIED_PRODUCT_LEN = 1622            # 產物 Tm 公式已驗證的最大長度 (bp)


def _init(base):
    """端點起始項 (dH, dS)：G/C 端與 A/T 端不同。"""
    return (0.1, -2.8) if base in "GC" else (2.3, 4.1)


def thermo(stem):
    """一段完全配對雙股的 (dH, dS)，含兩端起始項與鹽校正。"""
    pairs = [NN[stem[i:i + 2]] for i in range(len(stem) - 1)]
    pairs += [_init(stem[0]), _init(stem[-1])]
    dh = sum(p[0] for p in pairs)
    ds = sum(p[1] for p in pairs) + 0.368 * (len(stem) - 1) * math.log(NA_EQ)
    return dh, ds


def tm(seq):
    dh, ds = thermo(seq)
    return dh * 1000 / (ds + R * math.log(CONC)) - 273.15


def dg(stem):
    dh, ds = thermo(stem)
    return dh - T_DG * ds / 1000


def gc_percent(seq):
    return 100 * sum(c in "GC" for c in seq) / len(seq)


def run_length(seq):
    """最長單核苷酸連續數，或二核苷酸重複次數，取大者。"""
    best = 1
    for unit in (1, 2):
        for i in range(len(seq) - unit + 1):
            u, n = seq[i:i + unit], 1
            if unit == 2 and u[0] == u[1]:
                continue
            while seq[i + n * unit:i + (n + 1) * unit] == u:
                n += 1
            best = max(best, n)
    return best


def gc_clamp(seq):
    """3' 端最後 5 個鹼基內最長的連續 G/C。"""
    best = cur = 0
    for c in seq[-5:]:
        cur = cur + 1 if c in "GC" else 0
        best = max(best, cur)
    return best


def _stems(flags, min_len=3):
    """從布林序列中取出連續為 True 且長度 >= min_len 的區段 (start, end)。"""
    start = None
    for i, f in enumerate(list(flags) + [False]):
        if f and start is None:
            start = i
        elif not f and start is not None:
            if i - start >= min_len:
                yield start, i
            start = None


def dimers(a, b):
    """每一種錯位排列取 ΔG 最低的連續配對段（>=3 bp），不扣錯配與凸環。"""
    out = []
    br = b[::-1]                       # b 寫成 3'->5'
    for off in range(-len(b) + 1, len(a)):
        flags = [0 <= i - off < len(b) and a[i] == br[i - off].translate(_COMP)
                 for i in range(len(a))]
        found = [(dg(a[s:e]), a[s:e]) for s, e in _stems(flags)]
        if found:
            out.append(min(found) + (off,))
    return sorted(out)


def hairpins(s, min_loop=3):
    """每一個摺疊中心取 ΔG 最低的連續莖（>=3 bp，環 >=3 nt），不扣環能量。"""
    out = []
    n = len(s)
    for center in range(2 * n - 1):    # 配對的兩個位置 i + j 固定
        flags = []
        for i in range(n):
            j = center - i
            flags.append(0 <= j < n and j - i > min_loop
                         and s[i] == s[j].translate(_COMP))
        found = [(dg(s[a:b]), s[a:b]) for a, b in _stems(flags)]
        if found:
            out.append(min(found) + (center,))
    return sorted(out)


def best(structs):
    """結構清單（已排序）中最穩定者的 ΔG；沒有結構為 0。"""
    return structs[0][0] if structs else 0.0


def product_tm(product):
    """產物 Tm 經驗公式：81.5 + 16.6·log10[K+] + 0.41·GC% − 675/N。"""
    return 81.5 + 16.6 * math.log10(MONO) + 0.41 * gc_percent(product) - 675 / len(product)


def ta_opt(tm_low, tm_prod):
    """最適黏合溫度；tm_low 為兩條引子中較低的 Tm。"""
    return 0.3 * tm_low + 0.7 * tm_prod - 14.9


# ---------------------------------------------------------------- 輸入
def clean_primer(seq, name="引子", min_len=5):
    """去掉空白並轉大寫；只允許 A/C/G/T，長度不足或含其他字元時丟出 ValueError。"""
    s = re.sub(r"\s", "", seq).upper()
    bad = sorted(set(s) - set("ACGT"))
    if bad:
        raise ValueError(f"{name}含有 A/C/G/T 以外的字元：{''.join(bad)}")
    if len(s) < min_len:
        raise ValueError(f"{name}太短（{len(s)} nt，至少 {min_len} nt）")
    return s


# ---------------------------------------------------------------- 模板
def load_template(path):
    """讀 GenBank / FASTA / 純序列。回傳 (序列, 環狀?)；檔案沒標明時環狀為 None。"""
    with open(path, encoding="utf-8", errors="replace") as fh:
        text = fh.read()
    circular = None
    if text.lstrip().startswith("LOCUS"):
        circular = "circular" in text.split("\n", 1)[0].lower()
        if "ORIGIN" not in text:
            raise ValueError("GenBank 檔沒有 ORIGIN 序列區")
        body = text.split("ORIGIN", 1)[1].split("//")[0]
    elif text.lstrip().startswith(">"):
        record = text.lstrip().split(">")[1]       # 只取第一筆
        body = record.partition("\n")[2]
    else:
        body = text
    seq = re.sub(r"[^A-Za-z]", "", body).upper()
    if not seq:
        raise ValueError("讀不到序列")
    return seq, circular


def find_sites(template, primer, circular):
    """完全比對。回傳 (正股位置, 反股位置)，位置為 1 起算的 (start, end)；
    環狀時 end 可能小於 start（跨過原點）。反股位置是引子反向互補在上股的位置。"""
    n, k = len(template), len(primer)
    if k > n:
        return [], []
    ext = template + template[:k - 1] if circular else template
    limit = n if circular else n - k + 1       # 合法起點（0 起算）的上限

    def scan(query):
        out, i = [], ext.find(query)
        while i != -1 and i < limit:
            out.append((i + 1, (i + k - 1) % n + 1))
            i = ext.find(query, i + 1)
        return out

    return scan(primer), scan(revcomp(primer))


def products(template, fwd, rev, circular):
    """列出正向與反向引子在模板上所有可能的產物，依長度排序。
    每筆：(起點, 終點, 長度, 序列)。線性要求反向引子在正向引子之後；
    環狀可跨過原點，產物最長不超過整條質體。"""
    n = len(template)
    plus, _ = find_sites(template, fwd, circular)
    _, minus = find_sites(template, rev, circular)
    out = []
    for f_start, _f_end in plus:
        for r_start, r_end in minus:
            if circular:
                length = (r_start - f_start) % n + len(rev)
                if length > n:
                    continue
                seq = (template + template)[f_start - 1:f_start - 1 + length]
            else:
                if r_start < f_start:
                    continue
                length = r_end - f_start + 1
                seq = template[f_start - 1:r_end]
            out.append((f_start, r_end, length, seq))
    return sorted(out, key=lambda x: x[2])


# ---------------------------------------------------------------- 報表
def _primer_line(name, s):
    return (f"{name:10s} len={len(s)} Tm={tm(s):.1f} GC={gc_percent(s):.1f} "
            f"Hairpin={best(hairpins(s)):.1f} SelfDimer={best(dimers(s, s)):.1f} "
            f"Run={run_length(s)} Clamp={gc_clamp(s)}")


def report(sense, anti, product=None, template=None, circular=False):
    print(_primer_line("Sense", sense))
    print(_primer_line("AntiSense", anti))
    print(f"CrossDimer={best(dimers(sense, anti)):.1f}")
    tm_low = min(tm(sense), tm(anti))
    if template is None:
        if product:
            tp = product_tm(product)
            print(f"Product len={len(product)} Tm={tp:.1f} TaOpt={ta_opt(tm_low, tp):.1f}")
        return
    shape = "環狀" if circular else "線性"
    print(f"模板 {len(template)} bp（{shape}）")
    plus_f, minus_f = find_sites(template, sense, circular)
    plus_r, minus_r = find_sites(template, anti, circular)
    print(f"Sense 位置 {plus_f or '找不到'}；AntiSense 位置 {minus_r or '找不到'}")
    for label, sites in (("Sense 反向互補位置", minus_f), ("AntiSense 正向位置", plus_r)):
        if sites:
            print(f"注意：{label} 也有比對 {sites}（方向顛倒）")
    prods = products(template, sense, anti, circular)
    if not prods:
        why = "（線性模板上反向引子必須在正向引子下游）" if not circular else ""
        print(f"找不到產物{why}")
    for f_start, r_end, length, seq in prods:
        tp = product_tm(seq)
        note = "" if length <= VERIFIED_PRODUCT_LEN else f"（>{VERIFIED_PRODUCT_LEN} bp 的產物 Tm 未經驗證）"
        print(f"Product {f_start}..{r_end} len={length} GC={gc_percent(seq):.1f} "
              f"Tm={tp:.1f} TaOpt={ta_opt(tm_low, tp):.1f}{note}")
    if len(prods) > 1:
        print(f"注意：共 {len(prods)} 個可能產物，引子在模板上不只一個結合位置")


# ---------------------------------------------------------------- 測試
def _synthetic_circular_tests():
    """合成質體測試：跨過原點、線性與環狀的差異。回傳 [(名稱, 是否通過, 實際值)]。"""
    rnd = random.Random(7)
    tpl = "".join(rnd.choice("ACGT") for _ in range(400))
    n = len(tpl)
    ext = tpl + tpl
    fwd = ext[379:379 + 25]            # 第 380 位起 25 nt，跨過原點
    rev = revcomp(tpl[30:55])          # 反向引子在上股的 31..55
    results = []
    plus, _ = find_sites(tpl, fwd, True)
    results.append(("跨原點正向引子位置", plus == [(380, 4)], plus))
    prods = products(tpl, fwd, rev, True)
    want = ext[379:n + 55]
    results.append(("環狀產物長度/序列", len(prods) == 1 and prods[0][3] == want
                    and prods[0][2] == n - 379 + 55, [p[:3] for p in prods]))
    results.append(("線性模板無產物", products(tpl, fwd, rev, False) == [], None))
    _, minus = find_sites(tpl, rev, True)
    results.append(("反向引子位置", minus == [(31, 55)], minus))
    f2, r2 = tpl[100:125], revcomp(tpl[200:225])
    p2 = products(tpl, f2, r2, False)
    results.append(("線性一般產物", len(p2) == 1 and p2[0][3] == tpl[100:225], [p[:3] for p in p2]))
    return results


# 公開序列 pUC19c（GenBank L09137.2，2686 bp）與常用 M13 / pUC 通用引子，
# 各引子與產物的預期值取自參考軟體對同一組輸入的輸出（無模板結構的欄位為 0.0）。
_PUC19 = os.path.join(os.path.dirname(os.path.abspath(__file__)), "test_data", "pUC19_L09137.fa")
_PAIRS = [
    # (標籤, 正向引子, 反向引子, 預期值)
    # 預期值：tm/gc/hp(髮夾)/self(自身二聚體)/run/clamp 皆為 (正向, 反向)；
    #        cross 為交叉二聚體；prod 為 (起點, 終點, 長度, 產物 Tm, TaOpt)
    ("A", "CCCAGTCACGACGTTGTAAAACG", "AGCGGATAACAATTTCACACAGG",
     dict(tm=(58.8, 55.9), gc=(52.2, 43.5), hp=(-3.0, 0.0), self=(-3.3, -1.0), run=(4, 3),
          clamp=(2, 2), cross=-2.1, prod=(364, 500, 137, 76.5, 55.4))),
    ("B", "GTAAAACGACGGCCAGT", "CAGGAAACAGCTATGAC",
     dict(tm=(49.6, 44.0), gc=(52.9, 47.1), hp=(0.0, 0.0), self=(-4.3, -2.9), run=(4, 3),
          clamp=(2, 1), cross=0.0, prod=(379, 481, 103, 75.6, 51.3))),
    ("C", "GTTTTCCCAGTCACGAC", "AGCGGATAACAATTTCACACAGGA",
     dict(tm=(47.5, 57.3), gc=(52.9, 41.7), hp=(0.0, 0.0), self=(-1.1, -1.0), run=(4, 3),
          clamp=(2, 2), cross=-1.3, prod=(359, 500, 142, 76.2, 52.7))),
    ("D", "GTAAAACGACGGCCAGT", "GTTCCACTGAGCGTCAGACC",
     dict(tm=(49.6, 56.4), gc=(52.9, 60.0), hp=(0.0, -2.3), self=(-4.3, -2.3), run=(4, 2),
          clamp=(2, 2), cross=-3.4, prod=(379, 1500, 1122, 81.4, 57.0))),
    ("E", "GTAAAACGACGGCCAGT", "TGGGAACCGGAGCTGAATGA",
     dict(tm=(49.6, 56.7), gc=(52.9, 55.0), hp=(0.0, 0.0), self=(-4.3, -4.2), run=(4, 3),
          clamp=(2, 1), cross=-2.3, prod=(379, 2000, 1622, 80.6, 56.4))),
]


def _public_template_checks():
    """pUC19 + 常用引子 vs 參考值。回傳 [(名稱, 算出值, 預期值)]；資料檔不存在時回傳 None。"""
    if not os.path.exists(_PUC19):
        return None
    tpl, circ = load_template(_PUC19)
    out = [("pUC19 長度", float(len(tpl)), 2686.0)]
    for label, f, r, e in _PAIRS:
        for i, tag in enumerate(("正", "反")):
            s = (f, r)[i]
            out += [
                (f"{label}{tag} Tm", tm(s), e["tm"][i]),
                (f"{label}{tag} GC%", gc_percent(s), e["gc"][i]),
                (f"{label}{tag} Hairpin", best(hairpins(s)), e["hp"][i]),
                (f"{label}{tag} Self dimer", best(dimers(s, s)), e["self"][i]),
                (f"{label}{tag} Run", float(run_length(s)), float(e["run"][i])),
                (f"{label}{tag} GC Clamp", float(gc_clamp(s)), float(e["clamp"][i])),
            ]
        out.append((f"{label} Cross dimer", best(dimers(f, r)), e["cross"]))
        start, end, length, tp_ref, ta_ref = e["prod"]
        prods = products(tpl, f, r, False)
        if len(prods) != 1 or prods[0][:3] != (start, end, length):
            out.append((f"{label} 產物位置/長度", -1.0, float(length)))
            continue
        tp = product_tm(prods[0][3])
        out += [
            (f"{label} 產物長度", float(prods[0][2]), float(length)),
            (f"{label} 產物 Tm", tp, tp_ref),
            (f"{label} TaOpt", ta_opt(min(tm(f), tm(r)), tp), ta_ref),
        ]
    return out


def _public_circular_tests():
    """pUC19 上跨過原點的引子（無參考軟體可對照，只驗證邏輯）。"""
    if not os.path.exists(_PUC19):
        return None
    tpl, circ = load_template(_PUC19)
    n = len(tpl)
    fwd = tpl[-12:] + tpl[:12]               # 跨過原點的 24 nt 正向引子
    rev = revcomp(tpl[100:124])
    prods = products(tpl, fwd, rev, True)
    want = tpl[-12:] + tpl[:124]
    return [
        ("FASTA 不標環狀 → circular 為 None", circ is None, circ),
        ("跨原點正向引子位置", find_sites(tpl, fwd, True)[0] == [(n - 11, 12)], None),
        ("跨原點環狀產物", len(prods) == 1 and prods[0][3] == want and prods[0][2] == 136,
         [p[:3] for p in prods]),
        ("同一對在線性模板上找不到", products(tpl, fwd, rev, False) == [], None),
    ]


def _input_tests():
    """輸入檢查：大小寫與空白、非法字元、過短。"""
    def raises(seq, **kw):
        try:
            clean_primer(seq, **kw)
        except ValueError:
            return True
        return False

    return [
        ("引子轉大寫並去空白", clean_primer(" ga gtc\ntga ") == "GAGTCTGA", None),
        ("拒絕 A/C/G/T 以外的字元", raises("GAGTCXGAGT"), None),
        ("拒絕過短的引子", raises("ACG"), None),
        ("產物序列可短於引子下限", clean_primer("ACG", min_len=1) == "ACG", None),
    ]


def test():
    pal = "GGATCC"                   # 迴文序列，自我配對整段 6 bp
    half = "AT" * 25 + "GC" * 25     # 100 bp、GC 50%
    checks = [                         # (名稱, 算出值, 預期值[, 容許誤差])
        ("Tm 公開範例", tm("CAGAAGTCCACTCATTCTCG"), 51.36, 0.005),
        ("Hairpin 無結構", best(hairpins("A" * 20)), 0.0),
        ("Self dimer 迴文 = 整段 ΔG", best(dimers(pal, pal)), dg(pal)),
        ("產物 Tm 手算（100 bp, 50% GC）", product_tm(half), 73.653),
        ("TaOpt 手算", ta_opt(50.0, 80.0), 56.1),
        ("GC% 手算", gc_percent("GGCCAATT"), 50.0),
        ("Run 單核苷酸", float(run_length("AAAGC")), 3.0),
        ("Run 二核苷酸重複", float(run_length("ATATATAC")), 3.0),
        ("GC Clamp 末 5 nt", float(gc_clamp("AAAAGC")), 2.0),
        ("GC Clamp 連續 4 個", float(gc_clamp("GCGCA")), 4.0),
    ]
    pub = _public_template_checks()
    if pub is None:
        print(f"略過公開序列測試：找不到 {_PUC19}")
    else:                              # 參考值只有一位小數，容許 0.06
        checks += [c + (0.06,) for c in pub]
    bad = 0
    for name, got, want, *tol in checks:
        ok = abs(got - want) <= (tol[0] if tol else 0.01)
        bad += not ok
        print(f"{'OK ' if ok else 'NG '} {name:30s} 算出 {got:9.3f}  預期 {want}")
    print(f"{len(checks) - bad}/{len(checks)} 通過")

    print("\n模板／環狀邏輯測試")
    for name, ok, info in (_synthetic_circular_tests() + (_public_circular_tests() or [])
                           + _input_tests()):
        bad += not ok
        print(f"{'OK ' if ok else 'NG '} {name}" + ("" if ok else f"  實際 {info}"))
    return 1 if bad else 0


def main(argv=None):
    ap = argparse.ArgumentParser(description="引子 Tm / ΔG / 產物計算，支援模板與環狀質體")
    ap.add_argument("sense", nargs="?")
    ap.add_argument("anti", nargs="?")
    ap.add_argument("-t", "--template", help="模板檔（GenBank / FASTA / 純序列）")
    shape = ap.add_mutually_exclusive_group()
    shape.add_argument("--circular", action="store_true", help="模板當環狀")
    shape.add_argument("--linear", action="store_true", help="模板當線性")
    ap.add_argument("--product", help="無模板時直接給產物序列")
    ap.add_argument("--test", action="store_true", help="與內建參考值比對")
    a = ap.parse_args(argv)
    if a.test:
        return test()
    if not (a.sense and a.anti):
        ap.print_help()
        return 2
    try:
        sense = clean_primer(a.sense, "正向引子")
        anti = clean_primer(a.anti, "反向引子")
        product = clean_primer(a.product, "產物序列", min_len=1) if a.product else None
        if a.template:
            tpl, file_circ = load_template(a.template)
            circ = True if a.circular else False if a.linear else bool(file_circ)
            report(sense, anti, template=tpl, circular=circ)
        else:
            report(sense, anti, product=product)
    except (OSError, ValueError) as err:
        print(f"錯誤：{err}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):        # 非 UTF-8 主控台也不要因中文輸出而報錯
        sys.stdout.reconfigure(errors="replace")
    sys.exit(main())
