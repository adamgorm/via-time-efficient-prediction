#!/usr/bin/env bash
set -euo pipefail
umask 077
cd "$(dirname "$0")"
bash run_exports.sh 06_export_projection_oof_predictions.R projection
