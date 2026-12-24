#!/bin/bash
# Replication helper (not by the authors). Usage: run_demo.sh [demo|sensitivity]
set -euo pipefail
cd "$(dirname "$0")/.."
mode="${1:-demo}"
OUT_DIR="${OUT_DIR:-$(mktemp -d)}"
HOME="$(mktemp -d)"
export OUT_DIR HOME
case "$mode" in
  demo) script=demo ;;
  sensitivity) script=sensitivity ;;
  *) echo "unknown mode: $mode" >&2; exit 2 ;;
esac
# The authors' estimator loop, cut out at run time, so that sensitivity.m can
# start the same lines from other poses.
sed -n '/^%% M estimator/,/^RR=RR0/p' main_registration_realdata.m > "$HOME/authors_estimator.m"
export EST_DIR="$HOME"
timeout "${DEMO_TIMEOUT:-3000}" xvfb-run -a -s "-screen 0 1280x960x24" \
  octave --no-init-file --quiet --path "$PWD/docker/shims" --path "$PWD/docker" --path "$PWD" "docker/$script.m"
