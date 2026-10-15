# ProcessTracker（実行状況の記録）

scRecounter は、各 Run の処理の状況をローカルの PostgreSQL（表 `experiment_process`）に記録します。
この記録は常に有効で、`main.nf` が `PROCESS_TRACKER_START` / `PROCESS_TRACKER_FINISH` と、終了時の後始末（`workflow.onComplete`）を呼びます。

## 記録の単位

- 1 行 = 1 つの Run（accession）× 1 つの処理の版。
- `id` は `<experiment_id>_<process_type>_<process_id>`。
  - `experiment_id` は `<sample>_<accession>`（例: `SRX22716300_SRR27024456`）。
  - `process_type` は常に `scRecounter`。
  - `process_id` は `VERSION` ファイルの中身（例: `version_1_2`）。
- `status`: `2` = 実行中（または中断）、`0` = 成功、`1` = 失敗。

## 流れ

| 段階 | スクリプト | すること |
| --- | --- | --- |
| 開始 | `bin/process_tracker_start.py`（process `PROCESS_TRACKER_START`） | 同じ `id` で `status = 0` の行があれば `SKIP` を出し、その Run は処理しない。無ければ `PROCEED` を出し、`status = 2` の行を書く（`status = 1` / `2` の行は上書きする。`status = 0` の行は上書きしない） |
| 終了 | `bin/process_tracker_finish.py`（process `PROCESS_TRACKER_FINISH`） | STAR の結果に応じて `status` を `0` か `1` にし、終了時刻を書く。SRA ファイルが `max_sra_size` を超えて外した Run は `1` |
| 後始末 | `bin/process_tracker_interrupt.py`（`workflow.onComplete`） | その起動の開始時刻より後に始まり、`status = 2` のまま残った行を `1` にする（`errorStrategy 'ignore'` などで途中で落ちた Run） |

- 重複の判定は、その計算機のローカルの DB だけを見ます。別の計算機の DB にある成功は見えません。
- `-resume` で再開すると、`PROCESS_TRACKER_START` はキャッシュから再利用されるので、開始の行は書き直されません。

## 準備

### 1. PostgreSQL

`docker-compose.yml` で立ち上げる例（README の「Process Tracking Setup」も参照）:

```bash
docker pull postgres:16
docker compose up -d
```

### 2. 表と利用者

```bash
psql "host=localhost user=admin dbname=appdb password=<ADMIN_PASSWORD>" -c "CREATE USER <USER> WITH PASSWORD '<PASSWORD>';"
psql "host=localhost user=admin dbname=appdb password=<ADMIN_PASSWORD>" -c "CREATE TABLE IF NOT EXISTS public.experiment_process (id text primary key, experiment_id text, srx_accession text, organism text, analysis_date date, process_type text, status integer, start_datetime timestamp, finish_datetime timestamp, path text, process_id text, accessions_file text);"
psql "host=localhost user=admin dbname=appdb password=<ADMIN_PASSWORD>" -c "GRANT SELECT, INSERT, UPDATE, DELETE ON public.experiment_process TO <USER>;"
```

- `srx_accession` の列には、実際には Run の accession（SRR など）が入ります。

### 3. 接続の設定

リポジトリの直下に `.env.local` を置きます（`bin/db_utils.py` の `db_connect_local()` が読みます）。

```
LOCAL_DB_HOST=localhost
LOCAL_DB_NAME=<DB_NAME>
LOCAL_DB_USER=<USER>
LOCAL_DB_PASSWORD=<PASSWORD>
LOCAL_DB_PORT=5432
```

## 状況の確かめ方

```sql
-- 実行中（または中断）の Run
SELECT experiment_id, start_datetime FROM experiment_process WHERE status = 2 ORDER BY start_datetime DESC;
-- 失敗した Run
SELECT experiment_id, finish_datetime FROM experiment_process WHERE status = 1 ORDER BY finish_datetime DESC;
-- 版ごとの件数
SELECT process_id, status, COUNT(*) FROM experiment_process GROUP BY process_id, status ORDER BY 1, 2;
```

## 注意

- ローカルの PostgreSQL だけに対応しています（GCP Cloud SQL への接続のコードは使われていません）。
- `.env.local` に接続情報を書くので、git には入れないでください。
