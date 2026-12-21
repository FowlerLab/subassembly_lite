# Slack Run Announcements (`#ngs_sequencing`)

`subassembly-lite notify-slack` compiles a concise per-library summary (passing reads, soft/strict filtered clones, Top-50% barcode usability, single-AA clones, distinct AA substitutions covered, and QC warnings) plus a **native Slack-previewable multi-page QC PDF** (built directly from each library's `qc/qc_report.html` plots using pure Matplotlib) and posts them to `#ngs_sequencing`.

It shares the exact same Fowler Lab Slack Bot Token configuration as `seqtoscore notify-slack` and `bclconvert notify-slack`.

## Token & Channel Lookup Order

1. Explicit `--token` / `--channel` CLI flags
2. Environment variables: `SUBASSEMBLY_SLACK_BOT_TOKEN` → `SEQTOSCORE_SLACK_BOT_TOKEN` → `SLACK_BOT_TOKEN` (and `SUBASSEMBLY_SLACK_CHANNEL` → `SEQTOSCORE_SLACK_CHANNEL`)
3. Local config files (recommended):
   - `~/.config/fowlerlab/slack_bot_token` (and `slack_channel`)
   - `~/.config/seqtoscore/slack_bot_token` (and `slack_channel`)

```bash
mkdir -p ~/.config/fowlerlab && chmod 700 ~/.config/fowlerlab
printf '%s\n' 'xoxb-PASTE-LAB-BOT-TOKEN-HERE' > ~/.config/fowlerlab/slack_bot_token
chmod 600 ~/.config/fowlerlab/slack_bot_token
printf '%s\n' 'C0123456789' > ~/.config/fowlerlab/slack_channel
```

## Preview First, Then Post

`notify-slack` defaults to **dry-run preview** and never posts unless `--send` is passed. Completion announcements include an `@channel` (`<!channel>`) mention by default; pass `--no-channel-mention` to suppress it (e.g. for retrospective backfills or tests).

```bash
# Dry-run preview (pass one or more clustering dirs, workspaces, or a batch root)
MPLCONFIGDIR=/tmp/mpl_cache uv run subassembly-lite notify-slack \
  /path/to/staged_run_outputs \
  --run-label 20261218_PacBio \
  --cluster-path /net/fowler/vol1/shared/pipeline_outputs/SUBASSEMBLY/20261218_PacBio

# Post summary + native multi-page QC PDF to #ngs_sequencing after confirming preview
MPLCONFIGDIR=/tmp/mpl_cache uv run subassembly-lite notify-slack \
  /path/to/staged_run_outputs \
  --run-label 20261218_PacBio \
  --cluster-path /net/fowler/vol1/shared/pipeline_outputs/SUBASSEMBLY/20261218_PacBio \
  --send
```

Additional options:
- `--rsync-host <host>` — override the SSH host used in copy-pasteable `rsync -avhP <host>:<cluster_path> .` commands (default: `nexus.gs.washington.edu`, also configurable via `SUBASSEMBLY_RSYNC_HOST`, `FOWLERLAB_RSYNC_HOST`, or `~/.config/fowlerlab/rsync_host`). Automatically included whenever the output path is a cluster path (`/net/...`, `/gscratch/...`, `/projects/...`).
- `--no-rsync` — omit the copy-pasteable `rsync` download block.
- `--no-channel-mention` — omit the default `@channel` (`<!channel>`) prefix.
