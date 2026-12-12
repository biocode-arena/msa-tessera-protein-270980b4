#!/bin/sh
set -eu
export OMP_WAIT_POLICY=PASSIVE
case "$0" in
    */*) dir=${0%/*} ;;
    *) dir=. ;;
esac
exec "$dir/tessera" "$1" "$2" "$3"
