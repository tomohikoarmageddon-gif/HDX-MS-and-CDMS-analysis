# PF uptake overlay

既存のスクリプトを変更・読み込みせずに、実測uptakeとPF指定の理論曲線を同じ図に描きます。
`pf_uptake_overlay.py` と `pf_uptake_overlay.ipynb` は同じ計算を使用します。

## 計算

Intrinsic exchange rateはPFからではなく、実際の配列・標識温度・pH/pDから
[HDXrate](https://github.com/Jhsmit/HDXrate) の `k_int_from_sequence()` で求めます。
HDXrateの出力は秒⁻¹です。指定したPFをペプチドの対象残基すべてに適用するEX2モデルです。

```text
k_obs,i = k_int,i / PF
D_ideal(t) = f_D * sum_i (1 - exp(-k_obs,i * t))
```

PF=1は無保護の予測、PFが大きいほど交換が遅くなります。複数PFの比較が可能です。
実測値へのPF fittingやEX1モデル、残基ごとの異なるPFはこのスクリプトの対象外です。

## 必要な条件

- `ph`: 標識反応液のpH測定値。HDXrateの補正で `pD = pH + 0.4 * f_D` とします。
- `ph_is_pd=True`: すでにpD補正済みの値を渡す場合。二重補正しません。
- `temperature_c`: 標識温度（℃）。HDXrateには273.15を足したKelvinを渡します。
- `d_fraction`: 混合後の標識液のD₂O比率（例: 90%なら0.9）。
- `full_d_d_fraction`: Full-D測定時のD₂O比率。デフォルト1.0ですが、実験条件に合わせてください。
- `reference`: `poly`（デフォルト）、`oligo`、`3ala`。HDXrateの参照パラメータを選択します。

温度変更によるバッファーpHの変化はHDXrateで自動補正されません。
実験条件を推測しないため、CLIではpH・温度・D₂O比率を必須とし、Notebookでは初期値をNoneにしています。

## 配列・末端の扱い

標識時は消化前のタンパク質中の内部配列であることを想定し、
`rate_context="internal"` をデフォルトにしています。配列の前後に計算用Alaを付けてHDXrateを呼び、
結果を元の配列に戻すことで、消化で生じた遊離N/C末端の効果を標識時の速度に混入させません。
HDXrateの内部アミド速度は直前と現在の残基で決まるため、保持する内部アミドの速度はこのAlaに依存しません。
タンパク質本来のN/C末端を含むペプチドには個別の末端条件が必要です。
遊離ペプチドを標識した実験には `rate_context="peptide"` を指定します。

デフォルトでは、消化後の交換損失を考慮してペプチド先頭2残基とProを取り込み量の和から除外します。
`exclude_nterm=1` に変更すれば先頭1残基だけを除外します。先頭のProを含め、位置に基づいて除外します。
理論上限Nはこのルールで数えた観測可能アミド数です。CSVのMax Dを理論上限として置き換えません。

配列の差を示す`X`は図タイトルだけに使います。速度計算は変異体ごとの実配列を使います。
計算用配列に未知残基Xがあればエラーとして知らせます。

## 縦軸とFull-D補正

`F`は同じ入力ファイル・State・ペプチド・Charge行のFull-Dの#D平均、
`N`は観測可能アミド数、`f_F`はFull-D条件のD₂O比率です。

| mode | 実測値 | 理論曲線 |
| --- | --- | --- |
| `corrected-d`（デフォルト） | `raw_D / F * N * f_F` | `D_ideal(t)` |
| `full-d` | `raw_D / F * 100` | `D_ideal(t) / (N * f_F) * 100` |
| `raw` | `raw_D` | `D_ideal(t) * F / (N * f_F)` |
| `max-d` | `raw_D / MaxD * 100` | `D_ideal(t) * F / (N * f_F) / MaxD * 100` |
| `observed-max` | `raw_D / 実測ピーク平均 * 100` | `D_ideal(t) / (N * f_D) * 100` |

### 実測最大値による正規化

Notebookで `MODE='observed-max'`、CLIで `--mode observed-max` を指定します。
各入力ファイル・Protein・Start/End・配列・Stateごとに、使用可能なCharge/繰り返し測定を
時間点ごとに平均し、その平均の最大値を分母にします。プロットの最大平均値が100%になります。
個々の測定値とSDも同じ分母でスケールします。SDや個々の反復値が100%を超えても切り詰めません。

理論曲線にはこの実測最大値を使いません。理論上限 `N * f_D` を100%として表示するので、
`100/N * sum(1 - exp(-k_int*t/PF))` になります。有限の測定時間内の理論最大値を
100%に引き伸ばすこともありません。PFが大きければ、表示範囲内で100%に届かない曲線になります。
このmodeではFull-DもCSVのMax Dも不要で、`BACK_EXCHANGE`は理論曲線に適用しません。
実測最大値の基準は `normalization_baselines.csv` に記録します。
正の実測ピークがない系列や、CSVなしの理論曲線のみの実行にはこのmodeを使用できません。

実測ピーク100%は「完全交換100%」と同義ではありません。実測値の形状を比較する正規化です。

Full/EmptyなどのState間で同じ配列・同じPFの理論曲線が一致する場合は、
図とGraphPad CSVにはPFごとに1系列だけ表示し、共通の曲線を`Theory`と表記します。
実測値は引き続きState別に表示します。バック交換保持率などにより理論値が異なる場合は個別に表示します。
`theoretical_uptake.csv`は出典を追えるようState別の計算値を保持します。
Notebookの最初のセルはモジュールを再読み込みするため、コード更新後も最初から実行すれば反映されます。

WTはWT自身、変異体はその変異体自身、reg1/reg2はそれぞれ自身のFull-Dを使います。
Full-Dがない／0以下の行に別サンプルの値を代用しません。必要なFull-Dが欠けていればエラーになります。
`missing_full_d="skip"`（CLI: `--missing-full-d skip`）を明示すると、その行を除外し、
除外内容を`skipped_rows.csv`に記録します。測定値だけ残して無補正にすることはありません。
raw/max-dでは `back_exchange="none"` でFull-D保持率の乗算を省けます。
corrected-d/full-dの実測補正にはこの設定にかかわらずFull-Dが必要です。

Full-Dによる保持率はペプチド全体の一律のバック交換を仮定した近似です。
残基ごとのバック交換速度を復元するものではありません。標識液とFull-DのD₂O比率が違うと、
Full-D百分率の理論plateauは `100 * f_D / f_F` となります。

## グループ化・出力

- `grouping="sample"`: 入力ファイル・Protein・Start/End・配列ごとに1図。すべてのStateを同じ図に描きます。
- `grouping="region"`: 同じreg・Start/Endを1図に重ねます。配列差はタイトルでXに置換します。
- `sequence`、`start`、`end`: 対象ペプチドを絞り込めます。

使用可能なCharge/繰り返し測定をまとめて平均±SDを表示します。
Chargeを生物学的反復とはみなさず、SDは観測値の散らばりを示します。
raw/max-dの理論保持率は、各行の観測数で重み付けした平均です。

出力は各ペプチドのPNGとGraphPad用XY形式CSV、全体の`experimental_uptake.csv`、
`theoretical_uptake.csv`、`intrinsic_rates.csv`、`skipped_rows.csv`、条件・入力ハッシュを記録した`run_settings.json`です。
GraphPad CSVは先頭列が数値の秒、実測繰り返しごとの列とPF曲線の列を持ちます。
曲線用に密な時間点を含め、その点の実測値は空欄です。

## 実行

通常のPython環境では以下の依存パッケージが必要です。

```bash
python3 -m pip install numpy matplotlib hdxrate==0.2.3
```

この作業フォルダーに存在する `.python_deps` と、専用の `.pf_uptake_deps` があれば自動的に使用します。

以下の条件は使い方を示す例で、実験条件の推定値ではありません。

```bash
python3 pf_uptake_overlay.py \
  '~/Documents/Uchiyama Lab/Theme_Plans/Caイオン/Experimental_data/HDX-MS/Data_finalver/AAV2WTFP_and_BX_peptidePOOL_reg1.csv' \
  --ph 7.0 --temperature-c 25 --d-fraction 0.9 \
  --pf 1 10 100 1000 --mode corrected-d \
  --start 541 --end 560 --output-dir pf_uptake_output
```

CSVなしで理論曲線だけを描く場合:

```bash
python3 pf_uptake_overlay.py --sequence IFGKQGSEKTNVDIEKVMIT \
  --ph 7.0 --temperature-c 25 --d-fraction 0.9 \
  --pf 1 10 100 1000 --times 0 1 10 60 180 600 3600 \
  --output-dir pf_theory_only
```

既存の`.py`、Notebook、入力CSVは編集しません。

## 印刷サイズ

PNGは縦：横=3：4、横9.144cm相当、600dpi（2160×1620px）で出力します。
A4横向きに3図を並べたとき、目盛り8.5pt、軸ラベル・タイトル9pt、凡例8pt相当で読める設計です。
凡例は図の下に2列で置きます。配置時は図の横幅を約9cmにすると想定した文字サイズになります。
