# ANEMONEDBpipeline

Analysis pipeline used in ANEMONE DB.

## 新しいシーケンスランの結果を受け取ったときに行うこと

作業は次の2段階です。

1. `analysis*.sh` で群集組成を得る
2. `composemembersdistfiles.sh` で参画機関に結果を共有する

以下では、スクリプト一式を置いたフォルダを「プロジェクトフォルダ」と呼びます。解析には [Claident](https://www.claident.org/) と SLURM が必要です。

### 1. 群集組成を得る(`analysis*.sh`)

#### 1-1. フォルダを作る

スクリプトは、カレントディレクトリの位置からチーム名・プロジェクト名・ラン名を読み取ります。そのため、プロジェクトフォルダの下に必ず次の3階層でランフォルダを作ります。

```
プロジェクトフォルダ/
  analysis.sh, combinecommunity.pl など(スクリプト一式)
  <チーム>/
    <プロジェクト>/
      <ラン>/                     <- ランフォルダ(ここで解析を実行する)
        forwardprimer.fasta
        reverseprimer.fasta
        index1.fasta
        index2.fasta
        fastq_undemultiplexed/    <- または fastq_demultiplexed/
        <locus>/                  <- locus ごとの入力ファイル(任意)と出力
```

例: `ANEMONE/2026ANEMONE/RUN05/`。入力ファイルの見本は `example/Team/Project/Run1/` にあります。

サンプル名は `<プロジェクト><ラン>__<index1.fasta での名前>__<locus>` になります(例: `2026ANEMONERUN05__S-SZW-11__MiFish`)。以降の表やリストでは、すべてこの完全なサンプル名を使います。

#### 1-2. ランフォルダに置くファイル

| ファイル | 内容 |
| --- | --- |
| `forwardprimer.fasta`、`reverseprimer.fasta` | プライマー配列。配列名を locus 名にする。1つのランに複数の locus があれば複数の配列を書く |
| `index1.fasta`、`index2.fasta` | インデックス配列。配列名がサンプル名の中央部分になる |
| `fastq_undemultiplexed/` | デマルチプレックス前の FASTQ(`*_R1_*`、`*_I1_*`、`*_I2_*`、`*_R2_*` の4種。`.fastq`、`.gz`、`.bz2`、`.xz` のいずれか) |
| `fastq_demultiplexed/` | デマルチプレックス済みの FASTQ を受け取った場合はこちらに置く(`fastq_undemultiplexed/` の代わり)。必要なら `replacelist.txt` をランフォルダに置く |

locus 名として使えるのは `MiFish`、`MiMammal`、`MiBird`、`MiDeca`、`Amph16S`、`MtInsects-16S` です。これ以外の名前があると、解析はデマルチプレックスの後で異常終了します。

#### 1-3. locus フォルダに置くファイル(任意)

`<ラン>/<locus>/` を作り、必要なものだけ置きます。ファイルがあるかどうかで処理が切り替わります。

| ファイル | 内容 | 置いた場合の動作 |
| --- | --- | --- |
| `standard.fasta` | 内部標準の配列 | 内部標準を分離して扱う |
| `stdconctable.tsv` | サンプルごとの、各内部標準の濃度(1 μL あたりのコピー数)。下の注意を参照 | 下の2つと合わせて3つ揃うと、1 mL あたりの DNA コピー数(`ncopiesperml`)を推定する |
| `solutionvoltable.tsv` | DNA 抽出時の溶出液量(μL 単位) | 同上。総抽出液内の総 DNA コピー数の算出に使う |
| `watervoltable.tsv` | 採集時に濾過した水量(mL 単位) | 同上。1 mL あたりの DNA コピー数の算出に使う |
| `replicatelist.txt` | 反復を統合する指定。タブ区切りで、1列目が統合後のサンプル名、2列目以降が反復のサンプル名 | 反復を1サンプルに統合する |
| `blanklist.txt` | 野外調査時に作成したネガティブコントロール(野外ブランク)。1行に1サンプル名 | 解析では使わない。参画機関への共有時に使う(2-3 参照) |
| `negativesamplelist.txt` | 抽出・PCR 時のネガティブコントロールや、不具合のあった「使用すべきでないサンプル」。1行に1サンプル名 | 同上 |

各表の書式は `example/Team/Project/Run1/MiFish/` を見本にしてください。

`stdconctable.tsv` の濃度は、PCR の際にサンプル鋳型 DNA 溶液(= DNA 抽出液)と内部標準 DNA 溶液を等量混合したと仮定した値です。等量混合でない場合は、等量混合に換算した濃度を記します。例えば、サンプル鋳型 DNA 溶液を10倍希釈してから等量混合した場合は、内部標準を10倍多く入れたことになるので、値を10倍にします。

`solutionvoltable.tsv` と `watervoltable.tsv` は、サンプル名の後に反復ごとの値をタブ区切りで並べます。各サンプルで2反復の濾過採集を行い、DNA 抽出液が2反復ある場合は、値が2列になります。野外ネガティブコントロールのように1反復のサンプルは、その行だけ値が1列になります。数値以外の列は無視されるので、追加の列にコメントを書くこともできます。

#### 1-4. 解析を実行する

ランフォルダの中に解析スクリプトへのシンボリックリンクを作り、そこをカレントディレクトリとして SLURM にジョブを投入します。

```sh
cd プロジェクトフォルダ/<チーム>/<プロジェクト>/<ラン>
ln -s ../../../analysis.sh .
sbatch analysis.sh
```

状況に応じて、次のスクリプトを使い分けます。

| スクリプト | 用途 |
| --- | --- |
| `analysis.sh` | 通常の解析。途中まで終わっている工程は飛ばして続きから実行する |
| `analysis_renew.sh` | 途中結果と出力をすべて消して最初からやり直す |
| `analysis_skipdemult.sh` | デマルチプレックスを飛ばし、既存の `<locus>/demultiplexed/` から解析する |
| `analysis_skipdemult_renew.sh` | デマルチプレックス結果は残し、それ以降をやり直す |
| `analysis_estimateonly.sh`、`analysis_estimateonly_renew.sh` | 分類群同定までの結果を使い、群集組成表の作成と濃度推定だけを行う |
| `analysis_plotonly.sh`、`analysis_plotonly_renew.sh` | ワードクラウド画像の作成だけを行う |

#### 1-5. 結果を確認する

- ログはランフォルダの `runlog_<ジョブ番号>.txt` に出ます。工程の区切りごとにスクリプトの行番号が出力されるので、途中で止まった場合は最後の数字が止まった位置です。
- 正常に終わると、`<ラン>/<locus>/` に次のファイルができます。
  - `community_qc_target.tsv`、`community_qc3nn_target.tsv`: 対象分類群の群集組成
  - `community_qc_nontarget.tsv`、`community_qc3nn_nontarget.tsv`: 非対象分類群の群集組成
  - `community_standard.tsv`: 内部標準(`standard.fasta` を置いた場合)
  - `demultiplexed/`: サンプルごとの FASTQ
  - `<サンプル名>/`: ワードクラウド画像
- 2段階目は `community_qc3nn_target.tsv` がある locus フォルダだけを対象にします。

### 2. 参画機関に結果を共有する(`composemembersdistfiles.sh`)

解析結果を参画機関ごとのフォルダへ出力します。前回から変更のあったランだけを処理するので、何度実行しても構いません。

```sh
sh プロジェクトフォルダ/composemembersdistfiles.sh
```

入出力の場所は、スクリプト冒頭の「settings」にまとめてあります(環境変数で上書きできます)。以下では、設定ファイルのフォルダを `membersconf/` と書きます。

#### 2-1. 事前に見直す設定ファイル

新しいランの内容によっては、実行前に次の3つを編集する必要があります。

| ファイル | 内容 | 編集が必要になる場合 |
| --- | --- | --- |
| `organizations.tsv` | ANEMONE 参画機関の略号リスト。1行に1つ(英大文字・数字3字)。2列目以降は無視されるのでメモを書ける | 新しい参画機関のサンプルが含まれるとき |
| `symlinks.tsv` | シンボリックリンクの表。`リンクのパス<TAB>リンク先`(共有フォルダからの相対パス)。担当者別(`<略号>_<氏名><TAB><略号>`)と機関間(`<略号A>/<略号B><TAB>../<略号B>/<略号B>`)の両方を書く | 担当者の追加・変更があるとき。ある機関に別の機関のデータも見せるとき |
| `sample2organization.tsv` | サンプル名と機関略号の対応表。1行目は `samplename<TAB>organization` | 新しいランのサンプルを共有するとき(毎回) |

対応表について、次の点に注意してください。

- 共有されるのは対応表に載っているサンプルだけです。載っていないサンプルは一切出力されません。
- 略号は `organizations.tsv` に載っているものに限ります。載っていない略号やサンプル名の重複があると、何も変更せずにエラーで終了します。
- 略号を `-` にすると「共有しない」と明示したことになり、下記の2つの一覧にも載らなくなります。
- 行を削除したり略号を変えたりすると、次回の実行で元の機関のフォルダからそのサンプルが削除されます。

#### 2-2. まず一度実行して、追記すべきサンプルを調べる

対応表に何を追記すればよいかは、一度実行すると分かります。実行のたびに、`membersconf/` に次の2つの一覧が作り直されます。

| 一覧 | 載るサンプル |
| --- | --- |
| `unassigned_samples.tsv` | 対応表に無く、サンプル名に `organizations.tsv` の略号を単語として含むもの(参画機関のサンプルの候補)。`suggestion` 列に、名前に含まれていた略号が入る |
| `ignored_samples.tsv` | 対応表に無く、略号も含まないもの(処理対象外)。ANEMONE Global 参画機関や受託分析のサンプルなどが入るが、実は参画機関のサンプルということもある |

手順は次のとおりです。

1. `sh プロジェクトフォルダ/composemembersdistfiles.sh` を実行する。
2. `unassigned_samples.tsv` を開き、参画機関のサンプルの行を `sample2organization.tsv` に写して、`organization` 列に略号を入れる。`suggestion` 列の略号が正しければ、それをそのまま使える。
3. `ignored_samples.tsv` に参画機関のサンプルがあれば、同じように写して略号を入れる。
4. もう一度実行する。追記した分だけが出力される。
5. 最終行の `unassigned samples` が0になっていれば、候補の取りこぼしはない。

注意点:

- `suggestion` 列は、名前に略号と同じ文字列が含まれているというだけの推定です。地点名などが偶然一致している場合があります。
- 新しい参画機関の略号は、`organizations.tsv` に登録するまで候補に挙がりません(`ignored_samples.tsv` 側に入ります)。
- インデックスホッピング由来のサンプル(`__配列+配列__`)と `__other` は、どちらの一覧にも載りません。件数だけ最終行に表示されます。

#### 2-3. 共有されないサンプル

`negativesamplelist.txt` に載っていて `blanklist.txt` に載っていないサンプルは、対応表に載っていても共有されません。過去に共有済みであれば、次回の実行で削除されます。

`blanklist.txt` に載っているサンプル(野外ブランク)は、`negativesamplelist.txt` にも載っていても共有されます。野外ブランクを共有するには、対応表への登録に加えて、解析結果のある locus フォルダの `blanklist.txt` に載せておいてください。

#### 2-4. 実行結果の見方

最終行に結果がまとめて表示されます。

```
finished: 7 runs updated, 0 adopted, 92 unchanged, 0 failed, 3 without result, 37 combined file sets made, 0 symbolic links changed, 0 unassigned samples, 1508 ignored samples (and 18389 of index-hopping etc.), 176 negative samples excluded, 7 warnings
```

| 表示 | 意味 |
| --- | --- |
| `runs updated` | 出力し直したラン(locus ごとに数える) |
| `unchanged` | 前回から変更が無く、何もしなかったラン |
| `failed` | 出力に失敗したラン。共有フォルダには反映されず、次回の実行でやり直す。0でなければログの `WARNING` を確認する |
| `without result` | `community_qc3nn_target.tsv` が無い locus フォルダ |
| `combined file sets made` | 結合ファイルを作り直した機関×locus の数 |
| `unassigned samples` | `unassigned_samples.tsv` の件数 |
| `ignored samples` | `ignored_samples.tsv` の件数 |
| `negative samples excluded` | 対応表に載っているが、2-3 の規則で共有しなかったサンプル数 |

共有フォルダの構成は次のとおりです。

```
<略号>/<略号>/<locus>/
  community_qc3nn_target_combined.tsv など      <- その機関の全ランをまとめた結合ファイル
  <チーム>/<プロジェクト>/<プロジェクト><ラン>/
    shareddate.txt                              <- この機関にこのランを初めて共有した日時(UTC)
    <サンプル名>/                               <- FASTQ、community_*.tsv.xz、ワードクラウド画像
```

`shareddate.txt` は、共有から半年後の全世界公開の判定に使います。一度記録された日時は、再解析や再出力をしても変わりません。

#### 2-5. その他

- 変更内容を先に確認したいときは、`DRYRUN=1 sh プロジェクトフォルダ/composemembersdistfiles.sh` とします。共有フォルダと設定ファイルは変更されません。
- 特定のランだけ処理したいときは、`RUNFILTER='2026ANEMONE/RUN05/'` のように、`<プロジェクト>/<ラン>/<locus>` に対する正規表現を指定します。この場合、2つの一覧は作り直されません。
- 同時に2つ実行しないでください。フォルダを NFS で共有している別のマシンから実行する場合は、特に注意が必要です。
- 表に無いシンボリックリンクや、解析結果側にランが見つからない出力は、警告が出るだけで削除されません。
- locus フォルダの無い古い配置のラン(ランフォルダ直下に解析結果があるもの)は対象外で、実行のたびに警告が出ます。
