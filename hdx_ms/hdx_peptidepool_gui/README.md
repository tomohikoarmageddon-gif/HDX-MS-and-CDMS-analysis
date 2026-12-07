# HDX PeptidePOOL Analyzer

HDExaminer PeptidePOOL CSVを読み込み、GUIから以下を出力します。

Full-Dの有無は読込時に自動判定します。Full-DデータがないCSVでは、
`% Full-D observed`とBack Exchangeを選択できない状態にし、
Valueを自動的に`Raw #D`へ切り替えます。

- 全ペプチドUptake plot（同一ペプチドの選択Stateを同じページに表示）
- State B - State A のWOODs plot（伝播SDエラーバー付き）
- WOODs PDF最終ページに全timepoint差分の積算plot
- State B - State A のペプチド単位Heat map
- Peptide level Back Exchange evaluation
- FASTAを用いたSequence coverage mapとcoverage統計
- Welch検定、F検定後t検定、RMS SD共通cutoffによる有意差解析
- 差分データCSV

`run_gui.command` をダブルクリックするか、Terminalで実行してください。

画面右側のスクロールバー、マウスホイール、トラックパッドで画面全体を
縦にスクロールできます。

```bash
./run_gui.command
```

## HTTP GUI

ブラウザで操作する場合は、Terminalで以下を実行してください。

```bash
./run_http.command
```

起動後、ブラウザで `http://127.0.0.1:8765/` を開きます。
PeptidePOOL CSVとFASTAはローカルファイルのパスを入力して読み込みます。
8765番ポートが使用中の場合は、`PORT=8766 ./run_http.command` のように
別ポートを指定できます。

## Value

- `% Full-D observed`
  - Full-Dデータがある場合のみ選択可能
- `% theoretical MaxD`
  - `先頭2残基を除いた残りの残基数 - 残り部分配列中のP数`
  - 先頭2残基にPが含まれていても、そのPは差し引きません
- raw `#D`

## Advanced options

- Common setting: DPI、figure width/height、plot threshold、フォント、文字サイズ
- Plot significance thresholdをプルダウンから選択
  - `Selected statistical method`: Significance testsタブで選択したWelch/StudentのCI幅から自動計算
  - `Manual threshold`: 手入力したthresholdを使用
- title、axis label、legend、gridの表示切替
- Uptake plotの色、marker、線幅、時間軸、SD error barの表示切替
- Uptake plotのY軸範囲
  - `Matplotlib automatic (current)`: データと表示中のSD error barから自動計算
  - `Minimum visual range`: Raw #Dと%表示で指定した最小表示幅を保証
- WOODsの正負・非有意・SD error barの色と表示切替
- 手入力の有意差thresholdと固定Y軸範囲
- WOODs積算ページの非有意領域を選択可能
  - 誤差伝播: `significance × sqrt(timepoint数)`
  - HDX style: `significance × timepoint数`
- Heat mapのcolor map、color limit、白色threshold、1ページのペプチド数
- `−threshold ～ ＋threshold` は白色で表示し、その外側からgradientを開始
- Heat mapの表示単位を選択
  - `Peptide-level`: 従来のペプチドごとのHeat map
  - `Apparent residue-level`: 正規化した重複ペプチド値を残基ごとに平均
- 見かけ残基レベルでは`% theoretical MaxD`または`% Full-D`を選択
- Heat mapのY軸ラベル形式
  - `Start_End`
  - `Start_End + sequence`
  - `Start+firstAA_End+lastAA`
- Back Exchange rank plotの色、histogramの色・bin幅、SD error barの表示切替
- Volcano plotの正方向有意、負方向有意、非有意、境界線の色
- Volcano plotの有意領域の薄い塗りと透明度

## Plot statistical tests

`Plot statistical tests`タブで、Uptake plotとVolcano plotに使用する検定を
個別に選択できます。

- Welch T-test
- Students T-test
- F-test

Uptake plotは`None`も選択できます。有意差があるTimepointには`*`を表示します。
F-testでは平均差ではなく分散差のp値を使用します。
UptakeとVolcanoで個別にsignificance alphaを指定できます。

Uptakeの`Minimum visual range`では、平均±SDの最小値・最大値を使用します。

```text
lower = minimum(mean - SD) - |minimum(mean - SD)| x lower padding (%)

if maximum(mean + SD) - lower >= selected minimum range:
    upper = maximum(mean + SD) + upper padding (%)
else:
    upper = maximum(mean + SD) + selected minimum range
```

初期値はRaw #Dで1.0 Da、%表示で20%、lower padding 5%、
upper padding 10%です。

## Significance tests

`Significance tests`タブで、以下を選択できます。

- Basicタブで選択したValueによる解析
- `Raw #D (no Full-D correction)`による解析
  - Full-Dによる正規化を行わず、観測されたD uptakeを直接検定
  - BasicタブのValue解析と同時出力可能
- Welch T-test
- Students T-test（等分散）
- F-test

統計方法は以下の3種類から1つを選択します。

- Welch T-test
  - Welch-Satterthwaiteの自由度とSEで各timepointのCIを計算
  - Sum CIは `SEsum = sqrt(sum(SE_i^2))`、`RMS SE x sqrt(timepoints)`、
    `RMS SE x timepoints (HDX style)` から選択
- Students T-test
  - 等分散を仮定し、pooled varianceと `df = N(A) + N(B) - 2` でCIを計算
  - Sum CIは `SDsum/SEsum = sqrt(sum(SE_i^2))`、
    `RMS pooled SE x timepoints (HDX style)` から選択
- F-test
  - 分散差の有無を検定
  - 分散差がない場合はStudent/Welchのどちらでも可、分散差がある場合はWelchを推奨

初期値は t-test alpha = 0.01、F-test alpha = 0.05です。

`Replicate N override = 0`では、データ内で最も頻出する反復数を自動使用します。

`Required consecutive timepoints`は、同じペプチドで同方向の有意差が
何Timepoint連続したら有意領域として採用するかを指定します。
詳細CSVの判定列と`significant_regions_<value>.csv`の抽出に使用されます。

出力:

- `significance_analysis_<value>.csv`
  - 方法別の非有意範囲、差の信頼区間、p値、単点判定、連続timepoint判定
- `significance_sum_ci_<value>.csv`
  - ペプチドごとの全timepoint合計Delta、Sum CI、p値、選択したsum計算法
- `significant_regions_<value>.csv`
  - 同方向の有意差がRequired consecutive timepoints以上続いたペプチド領域
- `volcano_<value>.pdf`
  - t検定法・TimepointごとのΔ uptake対−log10(p) plot
  - `p < 1 - confidence level`かつ`|Δ uptake| > significance`のみ着色
  - 境界線は左右の有意領域の輪郭部分だけ表示
  - 横線は`|Δ uptake|`より外側、縦線はconfidence limitより上側のみ
  - X軸は0を中心に左右対称とし、データ点を最前面に表示

Raw #Dの場合、ファイル名の`<value>`は
`raw_D_no_fullD_correction`になります。

## Sequence coverage map

`Sequence coverage map`タブでFASTAを選択すると、PeptidePOOLのProtein名と
FASTA IDを対応付けます。配列を指定残基数ごとに折り返し、配列文字と残基番号の
直下に、各ペプチドを重ならない独立レーンの横棒として表示します。
`Residues / row`と`Sequence blocks / page`でレイアウトを調整できます。

`Show uptake heat map below each sequence block`を選択すると、選択したStateの
全TimepointについてHeat mapを同じ残基座標へ追加します。
`% theoretical MaxD`または`% Full-D`で各ペプチドを正規化してから、
重複ペプチドの平均値を各残基へ投影します。未カバー領域は白で表示します。
Heat mapのカラーマップも選択できます。

この表示はペプチド値を残基位置へ投影した見かけの残基レベルであり、
個々の残基の交換量を直接測定・局所化したものではありません。

タブ内の表と`sequence_coverage_statistics.csv`には以下を出力します。

- Peptide number
- Sequence coverage (%)
- Redundancy
- Average peptide length

計算式:

```text
Sequence coverage (%) = covered residues / FASTA sequence length x 100
Redundancy = sum of all peptide lengths / FASTA sequence length
Average peptide length = mean(end - start + 1)
```

PDFは`sequence_coverage_map.pdf`として保存され、最初のページに統計表、
続くページにタンパク質ごとの折り返しcoverage mapを収録します。

## Back Exchange

各ペプチド・Stateについて以下で計算します。

```text
Back exchange (%) =
100 - (observed Full-D #D / theoretical MaxD * 100)
```

Stateごとに、Back Exchange昇順plotと分布histogramを1ページへ表示します。
