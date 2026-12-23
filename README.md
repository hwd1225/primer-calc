# primer-calc

引子（primer）計算小工具：只用 Python 標準庫，不需安裝任何套件。

計算項目：引子 Tm（SantaLucia 1998 最近鄰法）、Hairpin / Self dimer / Cross dimer 的 ΔG、GC%、Run、GC Clamp，以及在模板上的產物位置、長度、產物 Tm 和 TaOpt。模板支援 GenBank、FASTA、純序列檔，也支援環狀質體（產物可跨過原點）。

## 使用

需要 Python 3.8 以上。

```powershell
# 無模板
python primer_calc.py GTAAAACGACGGCCAGT CAGGAAACAGCTATGAC

# 有模板（GenBank 的 LOCUS 行會自動判斷環狀）
python primer_calc.py GTAAAACGACGGCCAGT CAGGAAACAGCTATGAC -t test_data/pUC19_L09137.fa --circular

# 強制當線性 / 環狀
python primer_calc.py 正向引子 反向引子 -t plasmid.gbk --linear
python primer_calc.py 正向引子 反向引子 -t plasmid.fa --circular

# 無模板時直接給產物序列
python primer_calc.py 正向引子 反向引子 --product 產物序列
```

範例輸出：

```
Sense      len=17 Tm=49.6 GC=52.9 Hairpin=0.0 SelfDimer=-4.3 Run=4 Clamp=2
AntiSense  len=17 Tm=44.0 GC=47.1 Hairpin=0.0 SelfDimer=-2.9 Run=3 Clamp=1
CrossDimer=0.0
模板 2686 bp（環狀）
Sense 位置 [(379, 395)]；AntiSense 位置 [(465, 481)]
Product 379..481 len=103 GC=54.4 Tm=75.6 TaOpt=51.3
```

Windows 可以改用 `primer_calc.bat`：雙擊後依提示輸入，或把模板檔拖到 bat 上，或直接帶參數（`primer_calc.bat 正向引子 反向引子 -t 模板檔`）。

引子只接受 A/C/G/T（大小寫皆可、可含空白），至少 5 nt。簡併鹼基與 LNA 不支援。

## 測試

```powershell
python primer_calc.py --test
```

測試包含：

- 以公開序列 pUC19c（GenBank L09137.2，2686 bp，`test_data/pUC19_L09137.fa`）和 5 對常用 M13 / pUC 引子，比對 91 項參考值（Tm、GC%、Hairpin、Self dimer、Run、GC Clamp、Cross dimer、產物長度、產物 Tm、TaOpt），產物長度 103 至 1622 bp。
- 環狀模板、跨原點產物、輸入檢查等邏輯測試。

找不到 `test_data` 時會略過公開序列的部分。

## 計算方法與限制

公式、參數和驗證範圍見 [計算方法.md](計算方法.md)。幾個限制：

- 產物 Tm 公式驗證到 1622 bp，更長的產物未驗證。
- 結構 ΔG 只計連續 Watson-Crick 配對（≥ 3 bp），沒有 loop、錯配、bulge、dangling end 項。
- 未實作評分（Rating）。
- 環狀產物沒有參考值可對照，只驗證位置、長度和序列。

## 授權

尚未指定授權條款。
