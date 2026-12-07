# PDLA参照モデルの理論uptake

既存のuptakeコードとは独立した`pdla_pf_profiles.py` / `.ipynb`です。
初期条件は直前のVP1u解析と同じpH測定値7.4、4℃、混合後D₂O比率0.9です。
PFは1, 10, 50, 100, 1000, 2500, 5000, 10000です。

## モデル

[HDXrate](https://github.com/Jhsmit/HDXrate)の`reference='poly'`を使用し、
`AAAAA`の中央（3番目）のAlaアミドのintrinsic exchange rateを取得します。
ここは遊離N/C末端補正の対象ではなく、PDLA参照パラメータで計算した内部Alaの速度です。
`AAAAA`は内部アミド速度を取得する計算用配列で、5残基PDLA鎖全体のuptakeを計算しているわけではありません。

```text
k_obs = k_int / PF
uptake_percent(t) = 100 * (1 - exp(-k_obs * t))
ideal_D_per_amide(t) = f_D * (1 - exp(-k_obs * t))
```

すべての内部アミドに同じ速度・PFを仮定するので、百分率の形状は鎖長に依存しません。
100%は標識液のD₂O比率に対応する理論平衡上限です。90% D₂Oなら100%時の理想取り込みは
1アミドあたり0.9 Dです。Full-D、実測ピーク、有限時間内の理論ピークによる正規化は行いません。

HDXrateの規約では、pH測定値を`pD = pH + 0.4 * f_D`で補正します。
入力がpD補正済みなら`PH_IS_PD=True`（CLI: `--ph-is-pd`）にします。

これはPDLAの参照交換速度に基づく理論曲線です。HDXrateの1文字配列入力はD/L立体化学を
区別せず、PDLAの実際の二次構造・鎖長による構造変化・残基ごとの異なるPFはモデル化しません。
PDLAが必ず完全に無構造という仮定も置きません。
PDLAと3-Alaの参照モデルの違いについては
[Stofella et al., 2025](https://doi.org/10.1021/acs.analchem.4c03631)を参照してください。

## 出力

- `pdla_pf_profiles.png`: 全8曲線を同一図に描画。縦：横=3：4、2160×1620px、600dpi。
- `pdla_pf_profiles_graphpad.csv`: 数値の秒をX列、各PFの取り込み%をY列としたGraphPad用CSV。
- `pdla_pf_profiles_long.csv`: PF・時間・uptake%・内部アミド1個あたりの理想#D。
- `pdla_pf_kinetics.csv`: 各PFのk_int、k_obs、半交換時間t1/2（秒）。
- `run_settings.json`: 条件、HDXrateバージョン、モデルの定義。

時間軸は対数、デフォルトは0.01～100000秒です。PF=1の速い交換とPF=10000の遅い交換の
両方を見られる範囲にしています。CSVにはt=0の行も含み、対数グラフには描きません。
実験の時間範囲だけを見る場合は`TIME_MIN_S=15`、`TIME_MAX_S=3600`などに変更できます。
約9cm幅で配置するとA4横向きに3図並べられる文字サイズです。

## 実行

```bash
python3 pdla_pf_profiles.py --output-dir pdla_pf_output
```

条件や表示範囲を変更する例:

```bash
python3 pdla_pf_profiles.py --ph 7.4 --temperature-c 4 --d-fraction 0.9 \
  --pf 1 10 50 100 1000 2500 5000 10000 \
  --time-min-s 15 --time-max-s 3600 --output-dir pdla_pf_experimental_window
```

`numpy`, `matplotlib`（3.7以上）, `hdxrate==0.2.3`が必要です。
スクリプトと同じディレクトリに`.python_deps`や`.pf_uptake_deps`があれば使用します。
Notebookでは`SCRIPT_DIR`をスクリプトの配置先に合わせてください。
