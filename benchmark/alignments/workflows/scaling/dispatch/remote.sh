#!/usr/bin/env bash
set -euo pipefail
umask 077
stage=$(mktemp -d /tmp/blaze-dispatch.XXXXXXXX)
trap 'rm -rf -- "$stage"' EXIT
cd "$stage"
tar -xf -
bash fetch.sh . >&2
bash execute.sh
