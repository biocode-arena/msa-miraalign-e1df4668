#!/bin/sh
set -eu
DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ ! -x "$DIR/miraalign" ]; then
  sh "$DIR/build.sh"
fi
exec "$DIR/miraalign" "$1" "$2" "${3:-1}"
