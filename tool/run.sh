#!/bin/sh
set -eu
dir=$(dirname "$0")
if [ ! -x "$dir/flankweave" ]; then "$dir/build.sh"; fi
exec "$dir/flankweave" "$@"
