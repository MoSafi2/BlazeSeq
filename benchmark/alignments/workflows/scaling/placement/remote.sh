#!/usr/bin/env bash
set -euo pipefail
umask 077
stage=$(mktemp -d /tmp/blaze-placement.XXXXXXXX)
trap 'rm -rf -- "$stage"' EXIT
cd "$stage"
tar -xf -
bash fetch.sh . >&2
bash execute.sh > placement.tar
bash frequency.sh > frequency.tar
tar -cf - placement.tar frequency.tar
