#!/usr/bin/env bash
# Fetch GSA (CNCB) runs over HTTPS with resume and retries, for the CENH3 ChIP-seq of jujube and Physcomitrium
# (Jacob, 2026-12-06). The qtrans client cannot reach its control server (qt.cncb.ac.cn:443 refused from this
# machine), but download.cncb.ac.cn serves the same files over HTTPS, with dropped connections now and then.
#   usage: scripts/cnca_fetch.sh SP GSA_DIR/CRA/CRR [GSA_DIR/CRA/CRR ...]
#   e.g.   scripts/cnca_fetch.sh zjujuba gsa6/CRA037441/CRR2653073 gsa6/CRA037441/CRR2653074
#   out:   scratch/<SP>/cenh3/fastq/<CRR>_{r1,r2}.fq.gz (the names scripts/pericen_cenh3_map.sh reads; GSA's
#          _f1/_r2.fastq.gz are renamed) and <CRR>_sta.xml (run metadata)
# Each file is resumed (curl -C -) until its size equals the server's Content-Length, then gzip -t checked. The
# server drops out for minutes at a time, so listings and sizes are retried for up to 4 h and downloads 2000 times.
set -uo pipefail
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
SP=${1:?species}; shift
B=https://download.cncb.ac.cn
OUT=$ROOT/scratch/$SP/cenh3/fastq; mkdir -p "$OUT"; cd "$OUT"
log() { echo "$(date '+%F %T') [$SP] $*"; }
size() { for t in $(seq 1 720); do
           n=$(curl -sSI --connect-timeout 20 --max-time 30 "$1" 2>/dev/null | tr -d '\r' | awk 'tolower($1)=="content-length:"{print $2}')
           [ -n "$n" ] && { echo "$n"; return 0; }; sleep 20; done; return 1; }
listing() { for t in $(seq 1 720); do
              x=$(curl -sS --connect-timeout 20 --max-time 30 "$1/" 2>/dev/null | grep -o 'href="CRR[^"]*"' | sed 's/href="//;s/"//')
              [ -n "$x" ] && { echo "$x"; return 0; }; sleep 20; done; return 1; }
for path in "$@"; do
  run=$(basename "$path")
  files=$(listing "$B/$path") || { log "$run: no listing"; continue; }
  for f in $files; do
    case $f in
      *_f1.fastq.gz|*_r1.fq.gz) dest=${run}_r1.fq.gz ;;
      *_r2.fastq.gz|*_r2.fq.gz) dest=${run}_r2.fq.gz ;;
      *) dest=$f ;;
    esac
    url="$B/$path/$f"; want=$(size "$url") || { log "$f: no size"; continue; }
    for t in $(seq 1 2000); do
      have=$(stat -c %s "$dest" 2>/dev/null || echo 0)
      [ "$have" = "$want" ] && break
      [ "$have" -gt "$want" ] && { log "$dest larger than server copy; restarting"; rm -f "$dest"; }
      curl -sS -C - --connect-timeout 20 --max-time 3600 --speed-limit 10000 --speed-time 120 -o "$dest" "$url" 2>/dev/null || sleep 30
    done
    have=$(stat -c %s "$dest" 2>/dev/null || echo 0)
    if [ "$have" != "$want" ]; then log "FAILED $dest ($have of $want bytes)"; continue; fi
    case $dest in *.gz) gzip -t "$dest" && log "ok $dest ($want bytes, gzip ok)" || log "CORRUPT $dest" ;;
                  *) log "ok $dest" ;; esac
  done
done
log "done"
