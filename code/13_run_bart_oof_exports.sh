#!/usr/bin/env bash
set -euo pipefail
umask 077
cd "$(dirname "$0")"
bash run_exports.sh 14_export_bart_oof_predictions.R bart
